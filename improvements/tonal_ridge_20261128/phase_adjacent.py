"""Measure adjacent-frame phase support near the sampled local ridge."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path

import numpy as np
from numba import njit
from scipy.fft import rfft
import soundfile as sf

from audio_compat import install
from batch import ROOT, inventory
from patch import PATCH_WINDOW_SECONDS, PATCH_HOP_SECONDS, _side
from ridge import CHUNK_SECONDS, CONTEXT_SECONDS
from run_job import log_error

ADJACENT_FEATURES=("phase_original_valid_fraction","phase_adjacent_valid_fraction",
                   "phase_adjacent_mean","phase_adjacent_coherent_fraction")


@njit(cache=True)
def anchors(db,excess,broad,rows,origin,hop,width,first):
    """Reconstruct the same bounded path used by the seeded model."""
    nframe,nbin=db.shape
    locations=np.full((len(rows),32),-1,np.int32)
    frequencies=np.zeros((len(rows),32),np.int16)
    previous=np.empty(45,np.float64)
    current=np.empty_like(previous)
    back=np.empty((32,45),np.int16)
    for j in range(len(rows)):
        start,end,low_hz,high_hz,center=rows[j,:5]
        a=max(0,int(np.ceil((start-origin)/hop-1e-5)))
        b=min(nframe-1,int(np.floor((end-origin)/hop+1e-5)))
        count=min(32,b-a+1)
        if count<3:
            continue
        stride=max(1.,(b-a)/(count-1))
        midpoint=center/width-first
        low=min(low_hz/width-first,midpoint-4)-4
        high=max(high_hz/width-first,midpoint+4)+4
        left=max(4,int(np.floor(max(midpoint-22,low))))
        right=min(nbin-5,int(np.ceil(min(midpoint+22,high))))
        bins=min(45,right-left+1)
        if bins<2:
            continue
        reach=min(6,max(2,int(round(2.7*stride))))
        for t in range(count):
            idx=a+int(round(t*stride))
            locations[j,t]=idx
            for k in range(bins):
                freq=left+k
                side=_side(db[idx],freq)
                point=min(15.,excess[idx,freq]-.72*max(0.,broad[idx]-1.))
                point+=.44*max(-8.,min(20.,side))-.045*abs(freq-midpoint)
                if t==0:
                    current[k]=point
                    continue
                best=-1e25
                best_parent=k
                for d in range(max(0,k-reach),min(bins,k+reach+1)):
                    jump=abs(d-k)/stride
                    value=previous[d]-.68*jump-.37*jump*jump
                    if value>best:
                        best=value
                        best_parent=d
                current[k]=point+best
                back[t,k]=best_parent
            for k in range(bins):
                previous[k]=current[k]
        k=np.argmax(previous[:bins])
        for t in range(count-1,-1,-1):
            frequencies[j,t]=left+k
            if t>0:
                k=back[t,k]
    return locations,frequencies


@njit(cache=True)
def interpolated_peak(db,excess,t,expected,first):
    k=int(round(expected))
    k=max(4,min(db.shape[1]-5,k))
    best_k=k
    best=-1e20
    # Within one bin of the interpolated coarse path, prefer the narrow,
    # locally strong peak closest to the estimated frequency.
    for from_k in range(max(4,k-1),min(db.shape[1]-4,k+2)):
        quality=excess[t,from_k]+.28*_side(db[t],from_k)-1.8*abs(from_k-expected)
        if quality>best:
            best=quality
            best_k=from_k
    k=best_k
    denom=db[t,k-1]-2*db[t,k]+db[t,k+1]
    subbin=.0
    if denom<-.01:
        subbin=max(-.5,min(.5,.5*(db[t,k-1]-db[t,k+1])/denom))
    return k, first+k+subbin


@njit(cache=True)
def agreement(db,excess,phase,locations,frequencies,first,nfft,hop):
    results=np.zeros((len(locations),4),np.float32)
    for j in range(len(locations)):
        last=-1
        for i in range(32):
            if locations[j,i]<0:
                break
            last=i
        if last<2:
            continue
        valid=0
        for i in range(1,last+1):
            a,b=locations[j,i-1:i+1]
            ka,kb=frequencies[j,i-1:i+1]
            if b-a<=4 and excess[a,ka]>0 and excess[b,kb]>0:
                valid+=1
        results[j,0]=valid/last
        attempted=0
        total=0
        coherent=0
        running=0.
        for i in range(last):
            left,right=locations[j,i:i+2]
            lower,upper=frequencies[j,i:i+2]
            # Only neighborhoods around the two anchor positions are
            # compared. Adjacent pairs never span the coarse path stride.
            for a in range(left,right):
                b=a+1
                if a-left>2 and right-b>2:
                    continue
                attempted+=1
                fa=lower+(upper-lower)*(a-left)/(right-left)
                fb=lower+(upper-lower)*(b-left)/(right-left)
                ka,freq_a=interpolated_peak(db,excess,a,fa,first)
                kb,freq_b=interpolated_peak(db,excess,b,fb,first)
                if excess[a,ka]<=0 or excess[b,kb]<=0:
                    continue
                total+=1
                # Center the frame-origin phase at each FFT bin.
                observed=phase[b,kb]-phase[a,ka]+np.pi*(kb-ka)
                expected=2*np.pi*hop*(freq_a+freq_b)/(2*nfft)
                aligned=np.cos(observed-expected)
                running+=aligned
                coherent+=aligned>=.55
        results[j,1]=total/max(1,attempted)
        results[j,2]=running/max(1,total)
        results[j,3]=coherent/max(1,total)
    return results


def read_features(audio,fs,start,rows):
    nfft=max(32,2*round(fs*PATCH_WINDOW_SECONDS/2))
    hop=max(1,round(fs*PATCH_HOP_SECONDS))
    first=max(1,int(np.ceil(500*nfft/fs)))
    last=min(nfft//2,int(19000*nfft/fs))
    if len(audio)<hop or last-first<10 or not len(rows):
        return np.zeros((len(rows),len(ADJACENT_FEATURES)),np.float32)
    window=np.asarray(.5-.5*np.cos(np.arange(nfft)*(2*np.pi/nfft)),np.float32)
    padded=np.pad(audio,(nfft//2,nfft//2))
    framed=np.lib.stride_tricks.sliding_window_view(padded,nfft)[::hop]
    spectra=rfft(framed*window,axis=1)[:,first:last+1]
    db=20*np.log10(np.maximum(abs(spectra),np.float32(1e-11)))
    step=max(1,round(1.5*fs/hop))
    background=[]
    for t in range(0,len(db),step):
        sample=db[max(0,t-step):min(len(db),t+step):5]
        level=int(.59*(len(sample)-1))
        background.append(np.partition(sample,level,axis=0)[level])
    background=np.asarray(background)
    index=np.arange(len(db))
    fraction=(index%step/step).astype(np.float32)[:,None]
    excess=db-((1-fraction)*background[index//step]+
               fraction*background[np.minimum(index//step+1,len(background)-1)])
    broad=np.clip(excess,-5,24).mean(axis=1)
    t,f=anchors(db,excess,broad,np.ascontiguousarray(rows),start,hop/fs,fs/nfft,first)
    return agreement(db,excess,np.angle(spectra),t,f,first,nfft,hop)


def scan(path,source):
    with np.load(source,allow_pickle=False) as f:
        rows,features=f["rows"],f["patch"]
    centers=(rows[:,0].astype(np.float64)+rows[:,1])/2
    supplements=np.zeros((len(rows),len(ADJACENT_FEATURES)),np.float32)
    with sf.SoundFile(path) as audio:
        fs=audio.samplerate
        chunk=round(CHUNK_SECONDS*fs)
        context=round(max(CONTEXT_SECONDS,2.5)*fs)
        for left in range(0,audio.frames,chunk):
            right=min(left+chunk,audio.frames)
            first,last=np.searchsorted(centers,[left/fs,right/fs])
            if first==last:
                continue
            origin=max(0,left-context)
            audio.seek(origin)
            data=audio.read(min(audio.frames,right+context)-origin,dtype="float32",always_2d=True)
            for channel in range(audio.channels):
                which=np.arange(first,last)[rows[first:last,13]==channel]
                if len(which):
                    supplements[which]=read_features(data[:,channel],fs,origin/fs,rows[which])
    return rows,np.column_stack((features,supplements))


def worker(task):
    path,base,out=task
    key=Path(path.parent.name)/(path.name+".npz")
    dest=out/key
    if dest.exists():
        return f"{path.name} retained"
    dest.parent.mkdir(parents=True,exist_ok=True)
    try:
        candidates,array=scan(path,base/key)
        tmp=dest.with_suffix(f".{os.getpid()}.part")
        with tmp.open("wb") as output:
            np.savez_compressed(output,rows=candidates,patch=array)
        tmp.replace(dest)
        return f"{path.name} {len(candidates)} adjacent assessments"
    except Exception as error:
        log_error("measure contiguous phase features",error,audio=str(path))
        raise


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folders",nargs="+")
    p.add_argument("--base",type=Path,default=Path("cache_patch"))
    p.add_argument("--output",type=Path,default=Path("cache_adjacent_4ms"))
    p.add_argument("--workers",type=int,default=7)
    p.add_argument("--file")
    args=p.parse_args()
    install()
    args.output.mkdir(parents=True,exist_ok=True)
    recipe={"features":ADJACENT_FEATURES,"source_hash":sha256(Path(__file__).read_bytes()).hexdigest()}
    (args.output/"recipe.json").write_text(json.dumps(recipe,indent=2)+"\n")
    files=[path for folder in args.folders for path in inventory(ROOT/folder)
           if args.file is None or args.file==path.name]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for line in pool.map(worker,[(path,args.base,args.output) for path in files]):
            print(line,flush=True)


if __name__=="__main__":
    main()
