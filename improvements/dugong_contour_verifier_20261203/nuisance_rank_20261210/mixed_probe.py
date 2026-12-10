"""Post-freeze waveform overlay sensitivity of the new acoustic branch."""
import time

import joblib
import numpy as np
from scipy.signal import butter, sosfiltfilt
from scipy.signal.windows import tukey
import soundfile as sf

from inputs import ARTIFACTS, OUT, ROLES, SR, Role, digest, read, metadata, source_boxes
from common import ROOT, dump
from morphology import FFT, HOP, measure as new_measure, spectrogram
from evidence import HOP as OLD_HOP, measure as old_measure, spectrum as old_spectrum
from check import OWNER
from replay_rank import percentile

# RMS is measured after the same filter on the original mixture and
# added waveform in the common span. It is not clean-call SNR.
LEVELS=(6.,0.)


def pcm(key,start,end):
    with sf.SoundFile(ROOT/key) as src:
        n=src.frames
        src.seek(max(0,start))
        q=src.read(min(n,end)-max(0,start),dtype="float32")
    return np.pad(q,(max(0,-start),max(0,end-n))),n


def matrix(audio,box,origin,count):
    row=box[None]
    old=old_measure(*old_spectrum(audio),row,origin//OLD_HOP)
    new,_=new_measure(*spectrogram(audio),row,origin,count)
    return np.column_stack((metadata(row),old,new))


def main():
    start=time.monotonic()
    owner=read(OWNER)
    inventory=read(ARTIFACTS/"inventory.json")["recordings"]
    listed=owner["cases"]
    negatives=[c for c in listed if owner["answers"][c["id"]]["verdict"]=="No target in box"]
    positives=[c for c in listed if c not in negatives]
    assert len(positives)==8 and len(negatives)==4
    examples=[]
    for target in positives:
        key=target["file"]; identity=inventory[key]; group=identity["group"]
        role=Role(ROLES[group]["fit"],group,key)
        root=OUT/"fits"/group/"models.joblib"
        assert digest(root)==read(root.with_suffix(".json"))["model_sha256"]
        model=joblib.load(root)["new"]
        with np.load(OUT/"calibration"/group/"score_distributions.npz",allow_pickle=False) as z:
            cal=z["morphology"]
        idn=target["box"]["id"]-1
        box=source_boxes(role,identity)[idn]
        begin,end=round(box[0]*SR),round(box[1]*SR)
        origin=((begin-SR)//OLD_HOP)*OLD_HOP
        stop=((end+SR+OLD_HOP-1)//OLD_HOP)*OLD_HOP
        wav,frames=pcm(key,origin-FFT//2,stop+FFT//2)
        offset=origin-FFT//2
        base=float(model.predict_proba(matrix(wav,box,origin,frames))[0,1])
        filters=butter(3,(max(150.,box[2]),min(17000.,box[3])),btype="bandpass",fs=SR,output="sos")
        for confuser in negatives:
            neg=confuser["box"]
            sample,_=pcm(confuser["file"],neg["start"],neg["end"])
            sample=sample*tukey(len(sample),.22).astype(np.float32)
            placed=(begin+end-len(sample))//2-offset
            original=wav[placed:placed+len(sample)]
            rms_a=np.sqrt(np.mean(sosfiltfilt(filters,original)**2))
            rms_b=np.sqrt(np.mean(sosfiltfilt(filters,sample)**2))
            if min(rms_a,rms_b)<1e-8:
                raise ValueError("Cannot align probe level")
            for db in LEVELS:
                mixed=wav.copy()
                mixed[placed:placed+len(sample)]+=sample*(rms_a/rms_b)*10**(-db/20)
                value=float(model.predict_proba(matrix(mixed,box,origin,frames))[0,1])
                p,q=percentile(cal,np.asarray([base,value]))
                examples.append(dict(call=target["id"],known_noise=confuser["id"],original_over_added_db=db,
                    original_score=base,mixed_score=value,original_percentile=float(p),mixed_percentile=float(q)))
    dest=OUT/"MIXED_PROBE.json"
    dump(dest,dict(scope="diagnostic synthetic waveform overlays, fixed candidate crop and new branch only",
                   original_over_added_db=list(LEVELS),probes=examples,
                   rank_freeze_sha256=digest(OUT/"RANK_FREEZE.json")))
    print(f"Completed {len(examples)} additive stress checks in {time.monotonic()-start:.2f}s")


if __name__=="__main__":
    main()
