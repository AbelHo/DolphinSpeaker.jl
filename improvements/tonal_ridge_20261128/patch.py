"""Score local phase and spectrogram path evidence around acoustic ridge proposals."""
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

from batch import ROOT, inventory
from event import hand_score
from ridge import CHUNK_SECONDS, CONTEXT_SECONDS, COLUMNS
from run_job import log_error

PATCH_THRESH = 11.6
PATCH_WINDOW_SECONDS = .012
PATCH_HOP_SECONDS = .004
PATCH_FEATURES = (
    "path_excess_mean", "path_excess_peak", "path_side_mean", "path_side_positive_fraction",
    "path_clean_support", "path_clean_run", "path_broad_excess", "path_highband_excess",
    "path_spectral_crest", "path_impulsive_fraction", "path_phase_mean", "path_phase_consistent",
    "path_turn_fraction", "path_net_shift", "path_moving_fraction", "path_concentration",
    "path_freq_bias", "path_endpoint_isolation", "path_harmonic_continuation",
    "path_inband_dominance", "path_transient_covariance", "path_waveform_crest",
)


@njit(cache=True)
def _mean_at(data, freq):
    return (data[freq-2] + data[freq-3] + data[freq-4]) / 3


@njit(cache=True)
def _side(level, k):
    return level[k] - max(_mean_at(level,k), (level[k+2]+level[k+3]+level[k+4])/3)


@njit(cache=True)
def phase_features(db, excess, phase, broad, high, crest, rows,
                   origin, hop, width, fft_len, first_bin, hop_frames):
    """A local dynamic path trades narrowband contrast against frequency motion.

    Track reconstruction uses the proposal only as a time and frequency search
    hint. The evidence is remeasured at a different resolution in the waveform.
    The phase residual compares observed phase with the integral of the path's
    interpolated frequency. This separates many isolated transients from a
    continuous oscillator without using annotated times, frequency or class.
    """
    output=np.zeros((len(rows),22),np.float32)
    ntime,nbins=db.shape
    max_steps=32
    max_bins=45
    prev=np.empty(max_bins,np.float64)
    upto=np.empty_like(prev)
    back=np.empty((max_steps,max_bins),np.int16)
    path=np.empty(max_steps,np.int16)
    for j in range(len(rows)):
        start, stop, lo_hz, hi_hz, center = rows[j,:5]
        a=max(0,int(np.ceil((start-origin)/hop-1e-5)))
        b=min(ntime-1,int(np.floor((stop-origin)/hop+1e-5)))
        count=b-a+1
        if count < 3:
            continue
        count=min(count,max_steps)
        stride=max(1.,(b-a)/(count-1))
        center_bin=center/width-first_bin
        low=min(lo_hz/width-first_bin,center_bin-4)-4
        high_bin=max(hi_hz/width-first_bin,center_bin+4)+4
        left=max(4,int(np.floor(max(center_bin-22,low))))
        right=min(nbins-5,int(np.ceil(min(center_bin+22,high_bin))))
        kcount=right-left+1
        if kcount < 2:
            continue
        kcount=min(kcount,max_bins)
        reach = min(6, max(2, int(round(2.7*stride))))
        for t in range(count):
            idx=a+int(round(t*stride))
            for k in range(kcount):
                freq=left+k
                side=_side(db[idx],freq)
                point=min(15.,excess[idx,freq]-.72*max(0.,broad[idx]-1.))
                point+=.44*max(-8.,min(20.,side))
                point-=.045*abs(freq-center_bin)
                if t == 0:
                    upto[k]=point
                    continue
                best=-1e25
                best_parent=k
                for d in range(max(0,k-reach),min(kcount,k+reach+1)):
                    jump=abs(d-k)/stride
                    value=prev[d]-.68*jump-.37*jump*jump
                    if value>best:
                        best=value
                        best_parent=d
                upto[k]=best+point
                back[t,k]=best_parent
            for k in range(kcount):
                prev[k]=upto[k]
        k=np.argmax(prev[:kcount])
        for t in range(count-1,-1,-1):
            path[t]=left+k
            if t>0:
                k=back[t,k]
        ev=output[j]
        run=0
        longest=0
        last_phase=0.
        last_freq=0.
        last_step=0.
        last_idx=-1
        phase_count=0
        diff_sum=0.
        ex_square=0.
        broad_square=0.
        cov=0.
        for t in range(count):
            idx=a+int(round(t*stride))
            k=path[t]
            val=min(30.,excess[idx,k])
            side=_side(db[idx],k)
            ev[0]+=val
            ev[1]=max(ev[1],val)
            ev[2]+=min(30.,side)
            ev[3]+=side>=5.
            clean=(val - 0.72*max(0.,broad[idx] - 1.)) >= 5 and side >= 3.5 and high[idx] <= 8.
            ev[4]+=clean
            run=run+1 if clean else 0
            longest=max(longest,run)
            ev[6]+=max(0.,broad[idx])
            ev[7]+=max(0.,high[idx])
            ev[8]+=max(0.,db[idx,k]-0.5*(db[idx,k-1]+db[idx,k+1]))
            ev[9]+=high[idx]>=8 or broad[idx]>=8
            denominator=db[idx,k-1]-2*db[idx,k]+db[idx,k+1]
            subbin=0.
            if denominator < -.01:
                subbin=max(-.5,min(.5, .5*(db[idx,k-1]-db[idx,k+1])/denominator))
            freq = first_bin+k+subbin
            # rFFT uses a frame-origin phase. Multiplying by (-1)^k transforms
            # integer-bin phases to a centered frame without changing power.
            phi = phase[idx,k] + np.pi*(first_bin+k)
            if t > 0:
                dt=idx-last_idx
                if dt<=4 and val>0 and excess[last_idx,path[t-1]]>0:
                    diff=phi-last_phase-2*np.pi*hop_frames*dt*(freq+last_freq)/(2*fft_len)
                    c=np.cos(diff)
                    ev[10]+=c
                    ev[11]+=c>=.55
                    phase_count+=1
                step=(freq-last_freq)/dt
                if t>1:
                    ev[12]+=step*last_step < 0 and min(abs(step),abs(last_step))>.18
                ev[14]+=abs(step)>.32
                diff_sum+=abs(step)
                last_step=step
            ev[16]+=abs(k-center_bin)*width
            strongest=val
            for f in range(4,nbins-4):
                value=excess[idx,f]
                if value>strongest:
                    strongest=value
            ev[19]+=val >= strongest-3
            ev[21]+=crest[idx]
            last_phase,last_freq,last_idx=phi,freq,idx
            cov+=val*max(0.,broad[idx])
            ex_square+=val*val
            broad_square+=max(0.,broad[idx])**2
        ev[5]=longest/count
        ev[10]/=max(1,phase_count)
        ev[11]/=max(1,phase_count)
        ev[12]/=max(1,count-2)
        ev[13]=abs(path[count-1]-path[0])*width
        ev[14]/=max(1,count-1)
        ev[15]=abs(path[count-1]-path[0])/max(1.,diff_sum*stride)
        # Narrowband sound beyond the proposed time limits suggests a fragment
        # of a sustained source. Probe the endpoint and its nearest neighbors.
        endpoint=0.
        later_harm=0.
        for sign in (-1,1):
            index=a if sign<0 else b
            k=path[0] if sign<0 else path[count-1]
            n=0
            adjacent=0.
            harmonics=0.
            for dt in (4,8,12,16):
                t=index+sign*dt
                if t<0 or t>=ntime:
                    continue
                peak=max(excess[t,k-1],excess[t,k],excess[t,k+1])
                adjacent+=max(0.,min(20.,peak))
                harm=2*(k+first_bin)-first_bin
                if harm>=1 and harm<nbins-1:
                    harmonics+=max(0., min(20.,max(excess[t,harm-1],excess[t,harm],excess[t,harm+1])))
                n+=1
            endpoint+=adjacent/max(n,1)
            later_harm+=harmonics/max(n,1)
        ev[17]=ev[0]/count-.5*endpoint
        ev[18]=.5*later_harm
        var_e=max(1., ex_square-ev[0]*ev[0]/count)
        var_b=max(1., broad_square-ev[6]*ev[6]/count)
        ev[20]=(cov-ev[0]*ev[6]/count)/np.sqrt(var_e*var_b)
        for c in (0,2,3,4,6,7,8,9,16,19,21):
            ev[c]/=count
    return output


def remeasure(audio, fs, orig, rows):
    nfft=max(32,2*round(fs*PATCH_WINDOW_SECONDS/2))
    hop=max(1,round(fs*PATCH_HOP_SECONDS))
    first=max(1,int(np.ceil(500*nfft/fs)))
    last=min(nfft//2,int(19000*nfft/fs))
    if last-first < 10 or len(audio)<hop or not len(rows):
        return np.zeros((len(rows),len(PATCH_FEATURES)),np.float32)
    win=np.asarray(.5-.5*np.cos(np.arange(nfft)*(2*np.pi/nfft)),np.float32)
    pad=np.pad(audio,(nfft//2,nfft//2))
    frame=np.lib.stride_tricks.sliding_window_view(pad,nfft)[::hop]
    transformed=rfft(frame*win,axis=1)[:,first:last+1]
    db=20*np.log10(np.maximum(abs(transformed),np.float32(1e-11)))
    phase=np.angle(transformed)
    refstep=max(1,round(1.5*fs/hop))
    refs=[]
    for pos in range(0,len(db),refstep):
        sample=db[max(0,pos-refstep):min(len(db),pos+refstep):5]
        q=int(.59*(len(sample)-1))
        refs.append(np.partition(sample,q,axis=0)[q])
    refs=np.asarray(refs)
    ii=np.arange(len(db))
    frac=(ii%refstep/refstep).astype(np.float32)[:,None]
    excess=db-((1-frac)*refs[ii//refstep]+frac*refs[np.minimum(ii//refstep+1,len(refs)-1)])
    ext=np.clip(excess,-5,24)
    broad=ext.mean(axis=1)
    upper = min(ext.shape[1]-1,max(0,int(np.ceil(11000*nfft/fs))-first))
    high=ext[:,upper:].mean(axis=1)
    # Time-domain peak-to-RMS ratio flags abrupt impulses irrespective of
    # where their spectral energy happens to project within the call band.
    crest=np.max(np.abs(frame),axis=1)/np.maximum(1e-8,np.sqrt(np.mean(frame*frame,axis=1)))
    return phase_features(db,excess,phase,broad,high,crest,np.ascontiguousarray(rows),
                          orig,hop/fs,fs/nfft,nfft,first,hop)


def acoustic_shortlist(rows):
    strength=hand_score(rows)
    duration=rows[:,1]-rows[:,0]
    return (strength>=PATCH_THRESH) | ((duration>=.082)&(rows[:,5]>=5.0)&(rows[:,7]>=5.2)&(rows[:,9]>=.78))


def scan(path, baseline):
    with np.load(baseline,allow_pickle=False) as cache:
        original=cache["rows"]
    selected=original[acoustic_shortlist(original)]
    centers=(selected[:,0].astype(np.float64)+selected[:,1])/2
    ids=np.argsort(centers,kind="stable")
    selected=selected[ids]
    centers=centers[ids]
    patch=np.zeros((len(selected),len(PATCH_FEATURES)),np.float32)
    with sf.SoundFile(path) as audio:
        fs=int(audio.samplerate)
        chunk=round(CHUNK_SECONDS*fs)
        context=round(max(CONTEXT_SECONDS,2.5)*fs)
        for left in range(0,audio.frames,chunk):
            right=min(left+chunk,audio.frames)
            xf=np.searchsorted(centers,left/fs,side="left")
            xl=np.searchsorted(centers,right/fs,side="left")
            if xf==xl:
                continue
            origin=max(0,left-context)
            audio.seek(origin)
            data=audio.read(min(audio.frames,right+context)-origin,dtype="float32",always_2d=True)
            for channel in range(audio.channels):
                which=np.arange(xf,xl)[selected[xf:xl,13]==channel]
                if len(which):
                    patch[which]=remeasure(data[:,channel],fs,origin/fs,selected[which])
    return selected,patch


def work(task):
    source, base, output = task
    dest=output/source.parent.name/(source.name+".npz")
    if dest.exists():
        return f"{source.name} retained"
    dest.parent.mkdir(parents=True,exist_ok=True)
    try:
        rows, patches=scan(source,base/source.parent.name/(source.name+".npz"))
        temp=dest.with_suffix(f".{os.getpid()}.part")
        with temp.open("wb") as stream:
            np.savez_compressed(stream,rows=rows,patch=patches,binary_layout=len(COLUMNS)+len(PATCH_FEATURES))
        temp.replace(dest)
        return f"{source.name} {len(rows)} local paths"
    except Exception as error:
        log_error("remeasure local acoustic paths",error,audio=str(source))
        raise


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folders",nargs="+")
    p.add_argument("--base",type=Path,default=Path("cache_common"))
    p.add_argument("--output",type=Path,default=Path("cache_patch"))
    p.add_argument("--file")
    p.add_argument("--workers",type=int,default=7)
    args=p.parse_args()
    from audio_compat import install
    install()
    args.output.mkdir(parents=True,exist_ok=True)
    args.output.joinpath("recipe.json").write_text(json.dumps({
        "features":PATCH_FEATURES,"common_band_hz":[1200,10500],"shortlist_hand_threshold":PATCH_THRESH,
        "window_s":PATCH_WINDOW_SECONDS,"hop_s":PATCH_HOP_SECONDS,"source_sha256":sha256(Path(__file__).read_bytes()).hexdigest()
    },indent=2)+"\n")
    paths=[path for folder in args.folders for path in inventory(ROOT/folder)
           if args.file is None or path.name==args.file]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(work,[(path,args.base,args.output) for path in paths]):
            print(row,flush=True)


if __name__=="__main__":
    main()
