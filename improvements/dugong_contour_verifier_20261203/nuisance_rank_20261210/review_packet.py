"""Prepare a small April comparison packet. No reviews enter model fitting."""
from dataclasses import dataclass
import csv
from html import escape
from pathlib import Path
import sys

from PIL import Image, ImageDraw
import numpy as np
import soundfile as sf

from inputs import ARTIFACTS, HERE, OUT, ROLES, SR, SEED, Role, digest, read
from common import ROOT, april, dump
from rank import feature_data
from metrics import _matching
from raven_io import read_table
from check import OWNER, raven

sys.path.append(str(HERE.parent/"alert_review"))
from build_packet import make_image

CONDITION=(0,1,2,3,5,9,12,26,28,29,30,31,32,33,34,35)


@dataclass
class Case:
    item: str
    key: str
    candidate: int
    score: float
    box: list
    shape: np.ndarray
    note: str


def feature(out,inventory,sha,key):
    group=inventory["recordings"][key]["group"]
    role=Role(ROLES[group]["fit"],group,key)
    return feature_data(role,out,inventory["recordings"][key],sha)[0]["new"]


def geometry(row,score):
    a,b,l,h=row[:4]
    return np.array([np.log(max(.018,b-a))/.5,np.log((l+h)/2)/.44,
                     np.log(max(90.,h-l))/.66,score*4.])


def choose(out,records,inventory):
    owner=read(OWNER)
    seen={x["file"] for x in owner["cases"]}
    feature_sha=digest(out/"FEATURE_FREEZE.json")
    known=[]
    for x in owner["cases"]:
        if x["id"] in ("case-08","case-10"):
            data=feature(out,inventory,feature_sha,x["file"])
            known.append(data[x["box"]["id"]-1,list(CONDITION)])
    nuisance,controls=[],[]
    for key,r in records.items():
        if key in seen:
            continue
        tab=raven(out,"selected","review_10",key)
        rows,ids,rank=read_table(tab)
        if not len(rows):
            continue
        z=feature(out,inventory,feature_sha,key)[ids][:,list(CONDITION)]
        if not r.targets:
            for j,b in enumerate(rows):
                if any(t.start<b[1] and t.end>b[0] and t.kind!="checkpoint" for t in r.labels):
                    continue
                nuisance.append(Case("",key,int(ids[j])+1,float(rank[j]),list(b[:4]),z[j],"water-like comparison"))
        else:
            for i,j,_ in _matching(r.targets,rows,.30,.10):
                if r.targets[i].kind=="chirp":
                    controls.append(Case("",key,int(ids[j])+1,float(rank[j]),list(rows[j,:4]),z[j],"Raven-matched chirp contrast"))
    if not nuisance or not controls:
        raise ValueError("Insufficient distinct case contrasts")
    spread=np.maximum(1e-3,np.std([x.shape for x in nuisance],axis=0))
    def distance(x):
        return min(np.mean(((x.shape-v)/spread)**2) for v in known)
    cases=[]
    for n in sorted(nuisance,key=distance):
        if n.key in seen:
            continue
        mate=min((p for p in controls if p.key not in seen and n.key!=p.key),
                 key=lambda p:np.sum((geometry(p.box,p.score)-geometry(n.box,n.score))**2),
                 default=None)
        if mate is None:
            continue
        seen.update((n.key,mate.key))
        cases.extend((n,mate))
        if len(cases)==8:
            break
    if len(cases)!=8:
        raise ValueError("Could not form four disjoint acoustic comparison pairs")
    rng=np.random.default_rng(SEED+47)
    for group in ROLES:
        candidates=[r for k,r in records.items() if k not in seen and r.frames>=8*SR
                    and inventory["recordings"][k]["group"]==group]
        r=candidates[int(rng.integers(len(candidates)))]
        seen.add(r.key)
        begin=int(rng.integers(r.frames-8*SR+1))
        cases.append(Case("",r.key,0,0.,[begin/SR,(begin+8*SR)/SR,0,16000],np.empty(0),
                          "uncued continuous window; file and start drawn without detection scores"))
    rng.shuffle(cases)
    for i,x in enumerate(cases,1):
        x.item=f"N{i:02}"
    return cases


def make_assets(case,public):
    row=case.box
    a,b=round(row[0]*SR),round(row[1]*SR)
    with sf.SoundFile(ROOT/case.key) as stream:
        assert stream.samplerate==SR and stream.channels==1
        start,end=(max(0,a-3*SR),min(len(stream),b+3*SR)) if case.candidate else (a,b)
        stream.seek(start)
        samples=stream.read(end-start,dtype="float32")
    assert len(samples)==end-start
    media=public/"media"
    stem=media/case.item
    sf.write(stem.with_suffix(".wav"),samples,SR,subtype="PCM_16")
    bounds=(start,end,0,16000)
    make_image(stem.with_suffix(".jpg"),samples,start,bounds,1024)
    rgb=Image.open(stem.with_suffix(".jpg"))
    assert rgb.size==(1250,350)
    if case.candidate:
        w,h=rgb.size
        draw=ImageDraw.Draw(rgb)
        box=((a-start)*w/(end-start),(16000-min(row[3],16000))*h/16000,
             (b-start)*w/(end-start),(16000-row[2])*h/16000)
        draw.rectangle(box,outline=(255,193,105),width=3)
        rgb.save(media/f"{case.item}-box.jpg",quality=94)
        with (media/f"{case.item}.Table.1.selections.txt").open("w",newline="") as file:
            wr=csv.writer(file,delimiter="\t",lineterminator="\n")
            wr.writerow(("Selection","View","Channel","Begin Time (s)","End Time (s)","Low Freq (Hz)","High Freq (Hz)"))
            wr.writerow((1,"Spectrogram 1",1,(a-start)/SR,(b-start)/SR,*row[2:4]))
    receipt=dict(item=case.item,recording=case.key,clip_start_sample=start,clip_end_sample=end,
                 candidate_id=case.candidate or None,original_box=case.box,draw=case.note,
                 acquisition_groups=list(ROLES),eligible_for_fitting=False,audio_sha256=digest(stem.with_suffix(".wav")))
    return receipt


def page(public,cases):
    cards=[]
    for x in cases:
        name=escape(x.item)
        extra=""
        if x.candidate:
            extra=(f'<details><summary>Show detector box</summary><img src="media/{name}-box.jpg" alt="Detector overlay">'
                   f'<p><a href="media/{name}.Table.1.selections.txt" download>Raven overlay</a></p></details>')
        cards.append(f'<section><h2>{name}</h2><audio controls preload="none" src="media/{name}.wav"></audio>'
                     f'<a href="media/{name}.wav" download>WAV</a><img src="media/{name}.jpg" alt="0 to 16 kHz spectrogram">{extra}</section>')
    intro=("Find calls before opening the detector overlay. For an alert mark what occupies the box and whether "
           "it is a whole call, a fragment, water or other interference, mixed call and noise, or unresolved. "
           "For an uncued clip mark any calls anywhere in the clip. Annotation in Raven is fine. "
           "Keep the clip ID and clip-relative boundaries.")
    text="""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>April nuisance and call comparison</title>
    <style>body{max-width:1180px;margin:2rem auto;padding:0 1rem;background:#f6faf9;color:#182a35;font:16px system-ui}
    section{margin:1rem 0;padding:1rem;background:#fff;border:1px solid #c9d8da;border-radius:.5rem} img{width:100%;display:block;margin:.6rem 0}
    audio{vertical-align:middle;margin-right:.8rem;max-width:75%} summary{cursor:pointer} h2{margin:.1rem 0 .5rem}</style>
    <main><h1>April nuisance and call comparison</h1><p>"""+escape(intro)+"</p>"+"".join(cards)+"</main></html>"
    (public/"index.html").write_text(text)


def main():
    records,_,inventory=april(ARTIFACTS)
    out=OUT/"review_packet"
    public=out/"public"
    (public/"media").mkdir(parents=True,exist_ok=True)
    cases=choose(OUT,records,inventory)
    receipts=[make_assets(x,public) for x in cases]
    assert len({c.key for c in cases})==12 and len(receipts)==12
    page(public,cases)
    dump(out/"PRIVATE_KEY.json",dict(purpose="diagnostic contrasts, not sampled population precision",
          source_sha256=digest(OUT/"RESULTS.json"),seed=SEED+47,cases=receipts))
    print(f"Prepared 12 distinct diagnostic clips at {public/'index.html'}")


if __name__=="__main__":
    main()
