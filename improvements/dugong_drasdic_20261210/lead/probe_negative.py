"""Probe the released DRASDIC negative-label API and a separately cued nuisance, on CPU.

This uses fixed owner-reviewed excerpts for mechanism checks. It does not measure
continuous-recording precision or tune a recipe. Run with the experiment venv.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import soundfile as sf
import torch
import torchaudio

HERE = Path(__file__).resolve().parent
VENDOR = HERE.parent / "vendor/drasdic_api"
AUDIO = Path("/media/spin/anas2/data/marecet/Acoustics-Abel/Hydromoth - PAM/DRC - dugong")
WEIGHT = VENDOR / "weights/drasdic_weights.pt"
WEIGHT_SHA = "446140a40ad1893b4bc6da1f0a37b65a0418299717b3f8a195d3a53e7885f91e"
REVISION = "2c5a4ae51db093142f2c9b9852e9f1cb98c87c8a"
SR = 48000
MODEL_SR = 16000
HOP = 320
sys.path.insert(0, str(VENDOR))
from drasdic.inference.interface import InferenceInterface


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def window(row, stretch, *, support, sham=False):
    total_seconds = 30 if support else 10
    pre_seconds = 10 if support else 5
    start = (row["event_start_sample"] - pre_seconds * SR // stretch) // 3 * 3
    frames = total_seconds * SR // stretch
    with sf.SoundFile(AUDIO / row["file"]) as source:
        assert source.samplerate == SR and source.channels == 1 and 0 <= start and start+frames<=len(source)
        source.seek(start)
        raw = source.read(frames, dtype="float32")
    a = row["event_start_sample"] - start
    b = row["event_end_sample"] - start
    assert 0 <= a < b <= len(raw)
    if sham:
        rng = np.random.default_rng(20261210)
        spectrum = np.fft.rfft(raw[a:b])
        shuffled = abs(spectrum) * np.exp(1j*rng.uniform(-np.pi,np.pi,len(spectrum)))
        shuffled[0] = spectrum[0]
        if (b-a)%2 == 0:
            shuffled[-1] = spectrum[-1]
        raw[a:b] = np.fft.irfft(shuffled, n=b-a).astype("float32")
    wave = torchaudio.functional.resample(torch.from_numpy(raw), SR, MODEL_SR*stretch)
    assert len(wave)==total_seconds*MODEL_SR
    return wave-wave.mean(), (a*stretch/SR,b*stretch/SR)


def table(span, label):
    return pd.DataFrame([{"Begin Time (s)":span[0], "End Time (s)":span[1], "Annotation":label}])


def clear(interface):
    interface.cached_support.clear()
    interface.min_support_vox_dur=float("inf")


def encode(interface,row,stretch,sham=False):
    clear(interface)
    audio, times = window(row,stretch,support=True,sham=sham)
    interface.load_support(audio,table(times,"POS"))
    assert len(interface.cached_support)==1
    return interface.cached_support[0]


def score(interface,encoded,wave):
    interface.cached_support=[encoded]
    y = interface.predict_logits(wave,batch_size=1).cpu()
    assert y.shape == (500,) and bool(torch.isfinite(y).all())
    return y


def check_noop(interface,train,negative,query,stretch):
    clear(interface)
    example, times = window(train,stretch,support=True)
    interface.load_support_long(example,table(times,"POS"))
    count=len(interface.cached_support)
    assert count==1
    wave,_ = window(query,stretch,support=False)
    before = interface.predict_logits(wave,batch_size=1)
    mindur=interface.min_support_vox_dur
    synthetic=torch.full((100,),-8.)
    synthetic[40:46]=8.
    decoder_before=int(interface._postprocess_logits(synthetic)[0].sum())
    water,wtimes=window(negative,stretch,support=True)
    created=interface.load_support_long(water,table(wtimes,"NEG"))
    after=interface.predict_logits(wave,batch_size=1)
    assert len(created)==0 and len(interface.cached_support)==count and torch.equal(before,after)
    return dict(positive_prompts=count, added_negative_prompts=len(created),
                unchanged_logit_frames=before.numel(), max_abs_logit_delta=float((after-before).abs().max()),
                min_duration_model_seconds=[mindur,interface.min_support_vox_dur],
                synthetic_active_frames_before_after=[decoder_before,int(interface._postprocess_logits(synthetic)[0].sum())])


def summarize(values,mask):
    x=values[mask]
    return dict(mean_logit=float(x.mean()), peak_logit=float(x.max()),
                mean_probability=float(x.sigmoid().mean()))


def run(path):
    panel_file=HERE/"correction_panel.json"
    panel=json.loads(panel_file.read_text())
    support={x["display"]:x for x in panel["decisions_in_budget_order"]}
    queries={x["display"]:x for x in panel["held_owner_checks"]}
    assert set(queries)=={2,7,8,9,12}
    assert subprocess.check_output(["git","-C",str(VENDOR),"rev-parse","HEAD"],text=True).strip()==REVISION
    assert sha(WEIGHT)==WEIGHT_SHA
    os.chdir(VENDOR)
    model=InferenceInterface("weights/drasdic_args.yaml",device="cpu")
    checkpoint=torch.load(WEIGHT,map_location="cpu",weights_only=True,mmap=True)
    saved=checkpoint["model_state_dict"]
    params=dict(model.model.named_parameters())
    missing=[k for k,v in params.items() if k not in saved or not torch.equal(v.detach(),saved[k])]
    if model.args["inputs"] != "audio" or set(missing) != {"feat_encoder.type_enc"}:
        raise ValueError(f"Unexpected differences for released audio checkpoint: {missing}")
    # CPU constructs this auxiliary parameter; the release has no key for it.
    # Fail if any test actually executes the auxiliary feature branch.
    def reject_auxiliary_branch(*_):
        raise RuntimeError("Audio probe invoked unsupported auxiliary feature path")
    model.model.feat_encoder.register_forward_pre_hook(reject_auxiliary_branch)
    result=dict(revision=REVISION,weights_sha256=WEIGHT_SHA,panel_sha256=sha(panel_file),device="cpu",
                matched_trainable_tensors=len(params)-len(missing),absent_unused_auxiliary_params=missing,
                trainable_parameter_count=sum(v.numel() for v in params.values()),
                numpy_version=np.__version__,torch_version=torch.__version__,experiments={})
    del checkpoint,saved
    for stretch in (1,2):
        noop=check_noop(model,support[1],support[5],queries[8],stretch)
        prompts={name:encode(model,support[display],stretch,sham) for name, display, sham in (
            ("local_chirp",6,False),("local_trill",1,False),("local_water",5,False),("sham_water",5,True))}
        by_query={}
        for display,row in queries.items():
            wave,times=window(row,stretch,support=False)
            center=(torch.arange(500)+.5)*HOP/MODEL_SR
            mask=(center>=times[0])&(center<times[1])
            assert mask.any()
            values={name:score(model,enc,wave) for name,enc in prompts.items()}
            scores={name:summarize(v,mask) for name,v in values.items()}
            for name in ("local_chirp","local_trill"):
                for nuisance in ("local_water","sham_water"):
                    scores[name+"_minus_"+nuisance]=summarize(values[name]-2*values[nuisance].sigmoid(),mask)
            by_query[display]=dict(observation=row["observation"],frame_centers_inside=int(mask.sum()),scores=scores)
        result["experiments"][str(stretch)]=dict(long_api=noop,held_query_excerpts=by_query)
    path.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=HERE/"negative_api_receipt.json")
    args=parser.parse_args()
    torch.set_num_threads(4)
    with torch.inference_mode():
        run(args.output.resolve())
