"""Prepare local audio, spectrograms and sample-clock overlays from archived April alerts."""
import base64
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates
from scipy.signal import stft
import soundfile as sf

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
AUDIO = Path("/media/spin/anas2/data/marecet/Acoustics-Abel/Hydromoth - PAM/DRC - dugong")
SR = 48000
CASES = [1, 8, 7, 3, 10, 24, 14, 2, 11, 15, 19, 21]


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def rectangle(row):
    return dict(id=int(row["Candidate ID"]), start=int(row["Begin Sample"]), end=int(row["End Sample"]),
                low=float(row["Low Freq (Hz)"]), high=float(row["High Freq (Hz)"]), kind=row["Estimated Type"])


def make_image(path, data, start, bounds, window):
    a,b,lo,hi = bounds
    hop = 96
    f,t,s = stft(data, SR, nperseg=window, noverlap=window-hop, nfft=1024, boundary="zeros")
    # Remove the stationary floor per frequency, retaining some absolute contrast.
    db = 20*np.log10(np.abs(s)+1e-10)
    floor = np.median(db, axis=1, keepdims=True)
    power = (db-floor) + .2*(floor-np.median(floor))
    width,height=1250,350
    freq = hi-(np.arange(height)+.5)*(hi-lo)/height
    sample = a+(np.arange(width)+.5)*(b-a)/width
    yy,xx=np.meshgrid(freq/f[1], ((sample-start)/SR-t[0])/(t[1]-t[0]),indexing="ij")
    pix=map_coordinates(power,[yy,xx],order=1,mode="nearest",prefilter=False)
    intensity=np.clip((pix+8)/30,0,1)**1.35
    stops=np.array([[12,24,34],[33,55,69],[72,100,113],[152,178,176],[252,244,207]])
    rgb=np.stack([np.interp(intensity,np.linspace(0,1,len(stops)),col) for col in stops.T],axis=-1)
    Image.fromarray(rgb.astype("uint8")).save(path,quality=92)


def main():
    cases=[]
    key={int(x["id"]):x for x in rows(ROOT/"root_cause_20261209/spotcheck_key.tsv")}
    labels=json.loads((ROOT/"artifacts/annotations.json").read_text())
    assets=HERE/"assets"
    assets.mkdir(exist_ok=True)
    for n in CASES:
        entry=key[n]
        file=entry["recording"]
        arm="box-only" if entry["stratum"]=="removed_empty" else "raven-20261209-corrected"
        root=ROOT/"artifacts/evaluation"/arm/"floor-0.075/calibration_selected/f2"
        path=root/"raven"/(file+".Table.1.selections.txt")
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        assert digest==json.loads((root/"raven_manifest.json").read_text())["files"][file]["sha256"]
        boxes=[rectangle(x) for x in rows(path)]
        box=next(x for x in boxes if x["id"]==int(entry["candidate"]))
        a,b=box["start"],box["end"]
        name=f"case-{n:02}"
        with sf.SoundFile(AUDIO/file) as src:
            assert src.samplerate==SR and src.channels==1
            start,end=max(0,a-6*SR),min(len(src),b+6*SR)
            src.seek(start)
            data=src.read(end-start,dtype="float32")
        sf.write(assets/(name+".wav"),data,SR,subtype="PCM_16")
        low=max(0,box["low"]-1100)
        high=min(24000,box["high"]+1100)
        views={"Detail":[max(start,a-round(.33*SR)),min(end,b+round(.33*SR)),low,high],
               "Sequence":[start,end,low,high],"Wide band":[start,end,0,max(16000,high)]}
        for index,bounds in enumerate(views.values()):
            make_image(assets/f"{name}-{index}.jpg", data,start,bounds,512 if index==2 else 1024)
        neighbors=[x for x in boxes if x["id"]!=box["id"] and x["end"]>start and x["start"]<end]
        ref=[dict(start=x["start_sample"],end=x["stop_sample"],low=x["low_hz"],high=x["high_hz"],
                  kind=x["disposition"],id=x["selection"]) for x in labels if x["recording"]==file
             and x["stop_sample"]>start and x["start_sample"]<end and x["disposition"] in ("chirp","trill")]
        task={"local_near":"extent","matched_control":"shape"}.get(entry["stratum"],"presence")
        cases.append(dict(id=name,file=file,arm=arm,table_sha256=digest,rate=SR,start=start,end=end,
                          task=task,box=box,neighbors=neighbors,reference=ref,views=views))
    payload=json.dumps(cases,sort_keys=True,separators=(",",":"))
    version=hashlib.sha256(payload.encode()).hexdigest()[:16]
    (HERE/"packet.js").write_text(f"const PACKET_ID='april-{version}';\nconst CASES={payload};\n")
    embedded = {}
    for case in cases:
        for path in sorted(assets.glob(case["id"]+"[.-]*")):
            mime = "audio/wav" if path.suffix == ".wav" else "image/jpeg"
            embedded[path.name] = "data:"+mime+";base64,"+base64.b64encode(path.read_bytes()).decode("ascii")
    page = (HERE/"index.html").read_text().replace('<link rel="stylesheet" href="review.css">',
        "<style>"+(HERE/"review.css").read_text()+"</style>")
    page = page.replace('<script src="packet.js"></script>',
        "<script>window.embeddedMedia="+json.dumps(embedded)+";"+(HERE/"packet.js").read_text()+"</script>")
    page = page.replace('<script src="review.js"></script>', "<script>"+(HERE/"review.js").read_text()+"</script>")
    (HERE/"April alert review.html").write_text(page)
    print(f"{len(cases)} April cases, {version}")


if __name__=="__main__":
    main()
