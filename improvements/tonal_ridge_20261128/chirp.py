"""Chirp-template alternative with no ridge association or labels at inference.

The bank uses frequency excursions on either side of the event center. It
coherently sums locally whitened spectrogram contrast along short rising,
falling, and bowed paths. Each template's time support defines its proposal.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from itertools import product
from pathlib import Path

import numpy as np
from numba import njit
from scipy.fft import rfft
import soundfile as sf

from batch import ROOT, inventory
from ridge import COLUMNS, CHUNK_SECONDS, CONTEXT_SECONDS, save, Scale
from run_job import log_error


CHIRP_CONFIG = dict(window_ms=10.667, hop_ms=5.333, low_hz=1200, high_hz=10500,
                    minimum_response=3.7, half_frames=[6,9,13])
# Bins of endpoint displacement at 48 kHz and 512 samples. The fractional
# slope allows smooth endpoints without requiring an integer bin jump per hop.
SHAPES = ((-9,2),(-7,0),(-6,3),(-5,1),(-4,3),(-4,0),(-3,4),(-3,-3),(-2,-5),
          (-2,6),(0,4),(0,-4),(2,5),(3,3),(4,0),(4,-3),(6,-3),(9,-2))
TEMPLATES = np.asarray([(half, start, stop) for half,(start,stop) in product(CHIRP_CONFIG["half_frames"], SHAPES)],
                       dtype=np.int64)


@njit(cache=True)
def search_paths(db, excess, side, evidence, broad, templates, minimum):
    response = np.zeros_like(evidence)
    winners = np.full(response.shape,-1,np.int16)
    frame_count,bins = evidence.shape
    for t in range(4,frame_count-4,2):
        for k in range(1,bins-1):
            if evidence[t,k] < 1:
                continue
            best = minimum
            for i in range(len(templates)):
                half, left, right = templates[i]
                if k+min(left,0,right)<0 or k+max(left,0,right)>=bins:
                    continue
                support, total, target = 0, 0., 0
                for point in range(-4,5):
                    dt = int(round(point * half / 4))
                    if t+dt < 0 or t+dt >= frame_count:
                        continue
                    df = int(round(-point * left / 4 if point<0 else point*right/4))
                    v = evidence[t+dt,k+df]
                    if v>0:
                        support += 1
                    total += v
                    target += 1
                if support >= 6 and target >= 7 and total / target > best:
                    best = total/target
                    winners[t,k] = i
            response[t,k] = best if winners[t,k] >= 0 else 0.
    output = []
    for t in range(4,frame_count-4,2):
        for k in range(1,bins-1):
            i = winners[t,k]
            if i < 0:
                continue
            half,left,right = templates[i]
            score = response[t,k]
            is_peak = True
            for dt in range(-4,5,2):
                if t+dt < 0 or t+dt >= frame_count:
                    continue
                for dk in range(-3,4):
                    if k+dk<0 or k+dk>=bins or (dt == 0 and dk == 0):
                        continue
                    if response[t+dt,k+dk] > score or (response[t+dt,k+dk] == score and (dt < 0 or (dt == 0 and dk < 0))):
                        is_peak = False
                        break
                if not is_peak:
                    break
            if not is_peak:
                continue
            count = 0
            snr = 0.
            max_db = 0.
            side_sum = 0.
            pulse = 0.
            over = 0.
            bwidth = 0.
            freq_sum = 0.
            high,low = float(k),float(k)
            begin,end = t,t
            for dt in range(-half,half+1):
                if t+dt<0 or t+dt>=frame_count:
                    continue
                df = int(round(-dt*left/half if dt<0 else dt*right/half))
                f = k+df
                value = db[t+dt,f]
                for off in (-1,1):
                    if f+off>=0 and f+off<bins and db[t+dt,f+off]>value:
                        value=db[t+dt,f+off]
                if evidence[t+dt,f] > 0:
                    over += 1
                    begin,end = min(begin,t+dt),max(end,t+dt)
                    high,low = max(high,f),min(low,f)
                snr += min(24,excess[t+dt,f])
                max_db = max(max_db,excess[t+dt,f])
                side_sum += min(25,side[t+dt,f])
                pulse += max(0,broad[t+dt])
                bwidth += value-db[t+dt,f]
                freq_sum += f
                count += 1
            if end-begin < half or count == 0:
                continue
            output.append((begin,end,low,high,freq_sum/count,snr/count,max_db,side_sum/count,
                           abs(right-left),over/count,abs(right+left)/half,
                           pulse/count,(abs(left)+abs(right))/max(1,2*half),score,bwidth/count))
    return output


def extract(samples,fs):
    nfft = max(32,2*round(fs*CHIRP_CONFIG["window_ms"]/2000))
    hop = max(1,round(fs*CHIRP_CONFIG["hop_ms"]/1000))
    first = max(5,int(np.ceil(CHIRP_CONFIG["low_hz"]*nfft/fs)))
    last = min(int(CHIRP_CONFIG["high_hz"]*nfft/fs),nfft//2-5)
    if last-first<6 or len(samples)<hop:
        return ()
    win = np.asarray(.5-.5*np.cos(np.arange(nfft)*(2*np.pi/nfft)),np.float32)
    padded = np.pad(samples,(nfft//2,nfft//2))
    frames = np.lib.stride_tricks.sliding_window_view(padded,nfft)[::hop]
    fft = rfft(frames*win,axis=1)[:,first-5:last+6]
    db = 20*np.log10(np.maximum(abs(fft),np.float32(1e-11)))
    step = max(1,round(fs*2/hop))
    refs = []
    for t in range(0,len(db),step):
        sampled = db[max(0,t-step):min(len(db),t+step):6]
        rank = int(.64*(len(sampled)-1))
        refs.append(np.partition(sampled,rank,axis=0)[rank])
    refs = np.asarray(refs)
    i = np.arange(len(db))
    part = (i%step/step).astype(np.float32)[:,None]
    mean = refs[i//step]*(1-part)+refs[np.minimum(i//step+1,len(refs)-1)]*part
    excess = db-mean
    broad = np.mean(np.clip(excess,-4,15),axis=1)
    clean = excess[:,5:-5] - 1.1*np.maximum(0,broad[:,None]-1)
    center = db[:,5:-5]
    left = (db[:,1:-9] + db[:,2:-8] + db[:,3:-7])/3
    right = (db[:,7:-3] + db[:,8:-2] + db[:,9:-1])/3
    side = center - np.maximum(left,right)
    # One-bin max pooling tolerates translation from sub-bin source frequency.
    signal = np.clip(.69*clean+.31*side-3.4,-5,20)
    padded = np.pad(signal,((0,0),(1,1)),constant_values=-5)
    evidence = np.maximum(signal,np.maximum(padded[:,:-2],padded[:,2:])-1.1)
    evidence = np.ascontiguousarray(evidence)
    rows = search_paths(center,clean,side,evidence,broad,TEMPLATES,CHIRP_CONFIG["minimum_response"])
    return rows,hop/fs,fs/nfft,first


def scan_chirps(path):
    rows = []
    with sf.SoundFile(path) as audio:
        fs = audio.samplerate
        chunk = round(fs*CHUNK_SECONDS)
        context = round(fs*CONTEXT_SECONDS)
        for first in range(0,audio.frames,chunk):
            read_start = max(0,first-context)
            owned_end = min(first+chunk,audio.frames)
            audio.seek(read_start)
            samples=audio.read(min(audio.frames,owned_end+context)-read_start,
                               dtype="float32",always_2d=True)
            for channel in range(audio.channels):
                result = extract(samples[:,channel],fs)
                if not result:
                    continue
                detected,hop,df,first_bin=result
                for a,b,lo,hi,mid,mean,peak,side,shift,fill,rough,impulse,slope,coherence,slack in detected:
                    start = read_start/fs+a*hop
                    end = read_start/fs+b*hop
                    center = 0.5*(start+end)*fs
                    if center < first or (owned_end<audio.frames and center>=owned_end):
                        continue
                    rows.append((max(0,start-hop),min(audio.frames/fs,end+hop),
                                 (lo+first_bin)*df,(hi+first_bin)*df,(mid+first_bin)*df,
                                 mean,peak,side,shift*df,fill,rough,impulse,
                                 2,channel,slope*df/hop,0.,slack,coherence,0.))
    return np.array(rows,dtype=np.float32).reshape(-1,len(COLUMNS))


def run_file(job):
    path,cache,base=job
    folder=path.parent.name
    dest=cache/folder/(path.name+".npz")
    if dest.exists():
        return path.name+" retained"
    try:
        chirps=scan_chirps(path)
        rows=chirps
        if base is not None:
            with np.load(base/folder/(path.name+".npz"),allow_pickle=False) as f:
                rows=np.concatenate((f["rows"],chirps))
                original=json.loads(str(f["metadata"]))["scales"]
        else:
            original=[]
        save(dest,rows,path,tuple(Scale(**scale) for scale in original))
        # A separate provenance record distinguishes this cache from the two-scale-only scan.
        # The fit/validation workflow pins this independently of the core-scale metadata.
        return f"{path.name} {len(chirps)} template proposals {len(rows)} total"
    except Exception as error:
        log_error("chirp template scan",error,audio=str(path),output=str(dest))
        raise


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder")
    parser.add_argument("cache",type=Path)
    parser.add_argument("--base",type=Path)
    parser.add_argument("--file")
    parser.add_argument("--workers",type=int,default=6)
    args=parser.parse_args()
    inputs=inventory(ROOT/args.folder) if args.file is None else [ROOT/args.folder/args.file]
    args.cache.mkdir(parents=True,exist_ok=True)
    (args.cache/"chirp_config.json").write_text(json.dumps(dict(profile=CHIRP_CONFIG,shapes=SHAPES),indent=2)+"\n")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for line in pool.map(run_file,[(p,args.cache,args.base) for p in inputs]):
            print(line,flush=True)


if __name__=="__main__":
    main()
