"""Verify that a long clean signal retains adjacent-frame phase evidence."""
import json
from pathlib import Path

import numpy as np

from phase_adjacent import ADJACENT_FEATURES, read_features


def main():
    fs=48000
    t=np.arange(3*fs)/fs
    noise=np.random.default_rng(280426).normal(0,.002,len(t)).astype(np.float32)
    clean=noise.copy()
    keep=(t>=1)&(t<=2)
    clean[keep]+=np.sin(2*np.pi*2450*t[keep]).astype(np.float32)*.1
    row=np.zeros((1,19),np.float32)
    row[0,:5]=[1.0,2.0,2400.0,2500.0,2450.0]
    tone=read_features(clean,fs,0,row)[0]
    silence=read_features(np.zeros_like(clean),fs,0,row)[0]
    assert tone[0]==0, tone
    assert tone[1]>.85 and tone[2]>.85 and tone[3]>.85, tone
    assert np.all(silence==0),silence
    record=dict(frequency_hz=2450,duration_s=1,fs=fs,
                tone={k:float(v) for k,v in zip(ADJACENT_FEATURES,tone)},
                silence={k:float(v) for k,v in zip(ADJACENT_FEATURES,silence)})
    Path("phase_adjacent_synthetic.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(record),flush=True)


if __name__=="__main__":
    main()
