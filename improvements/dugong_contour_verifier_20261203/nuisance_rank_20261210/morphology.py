"""Label-free transient, harmonic and spectrotemporal morphology at proposal scale."""
from dataclasses import dataclass

import numpy as np
from numba import njit
from scipy.fft import rfft
from scipy.ndimage import uniform_filter1d
import soundfile as sf

SR = 48000
FFT = 1024
HOP = 192
HZ = SR/FFT
DT = HOP/SR
CORE = 24*SR
HALO = 8*SR
NT, NF = 14, 14
SAMPLE = 28
HANN = np.hanning(FFT + 1)[:-1].astype(np.float32)
LIMITS = np.array([375,950,1800,3200,5700,9300,13500,17500,22300])
NAMES = (
    "side_mean", "side_peak", "coherent_mean", "coherent_persistence",
    "local_peak_margin", "spectral_concentration", "half_power_width_hz",
    "frequency_span_hz", "signed_sweep_hz", "sweep_monotonicity", "frequency_curvature",
    "frequency_modulation", "harmonic_contrast", "harmonic_occupancy",
    "leading_tone", "trailing_tone", "max_inband_excess", "mean_inband_excess",
    "local_attack", "local_decay", "envelope_asymmetry", "envelope_roughness",
    "envelope_peak_location", "early_late_band_shift_hz", "broad_mean", "broad_peak",
    "broadband_synchrony", "offband_peak_at_tone_peak", "fraction_concurrent_bands",
    "broad_pre", "broad_post", "broad_attack", "broad_decay", "tone_leads_broad",
    "sustained_tail_to_peak", "late_narrowband_ringing", "patch_sparsity",
    "spectral_flux", "background_band_gradient", "local_median_band_level",
)


@dataclass
class Measure:
    matrix: np.ndarray
    patch: np.ndarray


def spectrogram(pcm):
    frames = np.lib.stride_tricks.sliding_window_view(pcm, FFT)[::HOP]
    x = rfft(frames * HANN, axis=1, workers=1)
    db = 20*np.log10(np.maximum(abs(x), np.float32(1e-8)))
    period = round(2 / DT)
    knots = np.unique(np.r_[np.arange(0, len(db), period), len(db)-1])
    measured = []
    for knot in knots:
        sample = db[max(0, knot-period):knot+period+1:10]
        target = int(.60*(len(sample)-1))
        measured.append(np.partition(sample,target,axis=0)[target])
    refs = np.array(measured)
    t = np.arange(len(db))
    right = np.searchsorted(knots,t,side="left").clip(0,len(knots)-1)
    left = np.maximum(0,right-1)
    interpolation = ((t-knots[left])/np.maximum(1,knots[right]-knots[left])).astype(np.float32)
    bg = refs[left]+interpolation[:,None]*(refs[right]-refs[left])
    z = db-bg
    smooth = uniform_filter1d(db, size=3, axis=1, mode="nearest")
    side = db.copy()
    side[:,5:-5] -= np.maximum(smooth[:,:-10], smooth[:,10:])
    offsets = np.rint(LIMITS/HZ).astype(int)
    off = np.column_stack([np.mean(np.clip(z[:,a:b],-5.,18.),axis=1)
                           for a,b in zip(offsets,offsets[1:],strict=False)])
    band = np.median(off,axis=1).astype(np.float32)
    return db,bg,z,side,off,band


@njit(cache=True)
def soft_path(z,side,indices,low,high):
    length = high-low
    previous = np.zeros(length)
    parents = np.empty((len(indices),length),np.int16)
    step_from = np.empty(length,np.int16)
    scratch = np.empty(length)
    for j,t in enumerate(indices):
        step = max(1,indices[j]-indices[j-1]) if j else 1
        cost = 1.1/max(1.,np.sqrt(step))
        for k in range(length):
            if k and previous[k] < scratch[k-1]-cost:
                scratch[k],step_from[k] = scratch[k-1]-cost,step_from[k-1]
            else:
                scratch[k],step_from[k] = previous[k],k
        for k in range(length-2,-1,-1):
            if scratch[k] < scratch[k+1]-cost:
                scratch[k],step_from[k] = scratch[k+1]-cost,step_from[k+1]
        for k in range(length):
            f = low+k
            value = .53*max(-8.,min(30.,z[t,f]))+.65*max(-8.,min(26.,side[t,f]))
            previous[k] = scratch[k]+value
            parents[j,k] = step_from[k]
    at = np.argmax(previous)
    path = np.empty(len(indices),np.int16)
    for j in range(len(indices)-1,-1,-1):
        path[j] = low+at
        at = parents[j,at]
    return path


@njit(cache=True)
def envelope_context(z,side,broad,a,b,lo,hi,t0,t1):
    values = np.zeros((2,4))
    for side_idx in range(2):
        left = a-max(5, int(.25/DT)) if side_idx == 0 else b
        right = a if side_idx == 0 else b+max(5,int(.25/DT))
        left,right = max(t0,left),min(t1,right)
        n = 0
        for t in range(left,right,3):
            tone = 0.
            for f in range(lo,hi):
                tone = max(tone,min(z[t,f],side[t,f]))
            values[side_idx,0] += tone
            values[side_idx,1] += broad[t]
            values[side_idx,2] = max(values[side_idx,2],broad[t])
            values[side_idx,3] = max(values[side_idx,3],tone)
            n += 1
        values[side_idx,0] /= max(1,n)
        values[side_idx,1] /= max(1,n)
    return values


@njit(cache=True)
def measure(db,bg,z,side,off,broad,boxes,origin,frames):
    matrix = np.zeros((len(boxes),len(NAMES)),np.float32)
    patches = np.zeros((len(boxes),NT*NF),np.int8)
    offset = origin//HOP
    valid_a = max(0,-offset)
    valid_b = min(len(z),(frames+HOP-1)//HOP-offset)
    for i,box in enumerate(boxes):
        a = max(valid_a,min(valid_b-1,int(np.floor(box[0]/DT))-offset))
        b = max(a+1,min(valid_b,int(np.ceil(box[1]/DT))-offset))
        lo = min(467,max(5,int(np.floor(box[2]/HZ))))
        hi = min(484,max(lo+2,int(np.ceil(box[3]/HZ))+1))
        ns = min(SAMPLE,b-a)
        idx = np.linspace(a,b-1,ns).astype(np.int32)
        ridge = soft_path(z,side,idx,lo,hi)
        amplitudes = np.zeros(ns)
        broad_in = np.zeros(ns)
        contours = np.zeros(ns)
        maxima = np.zeros(ns)
        contrast = np.zeros(ns)
        conc = width = harm = harm_on = edge = synch = simultaneous = flux = warm = 0.
        for j,t in enumerate(idx):
            f0 = ridge[j]
            contrast[j] = side[t,f0]
            contours[j] = max(-8.,min(35.,z[t,f0]))
            amplitudes[j] = db[t,f0]
            broad_in[j] = broad[t]
            peak = -1000.
            local_power = support = total = broad_m = broad_m2 = 0.
            active = 0
            for f in range(lo,hi):
                v = z[t,f]
                peak = max(peak,v)
                x = 10**(min(36.,max(-10.,v))*0.10)
                total += x
                if abs(f-f0)<=2:
                    local_power += x
                if v>=contours[j]-3.:
                    support += 1
                if j:
                    flux += abs(max(0.,z[t,f])-max(0.,z[idx[j-1],f]))
            maxima[j] = peak
            conc += local_power/max(1e-6,total)
            width += support*HZ
            if f0*2<495:
                h = f0*2
                hval = max(min(z[t,h],side[t,h]),min(z[t,h-1],side[t,h-1]),min(z[t,h+1],side[t,h+1]))
                harm += hval
                harm_on += hval>5
            else:
                harm += 0.
            for k in range(off.shape[1]):
                v = off[t,k]
                broad_m += v
                broad_m2 += v*v
                active += v>=3
            synch += max(0.,broad_m/off.shape[1]) / (1.+max(0.,broad_m2/off.shape[1]-(broad_m/off.shape[1])**2))
            simultaneous += active / off.shape[1]
            edge += z[t,f0]-(z[t,lo]+z[t,hi-1])*.5
            warm += bg[t,f0]
        nseg=max(1, ns//4)
        var = direction = curvature = rough = 0.
        for j in range(1,ns):
            change = ridge[j]-ridge[j-1]
            var += abs(change)
            direction += change
            rough += abs(contours[j]-contours[j-1])
            if j>=2:
                curvature += abs(ridge[j]-2*ridge[j-1]+ridge[j-2])
        stats=envelope_context(z,side,broad,a,b,lo,hi,valid_a,valid_b)
        out=matrix[i]
        peak_i=np.argmax(maxima)
        broad_i=np.argmax(broad_in)
        tone_mean=np.mean(contours)
        out[0],out[1],out[2]=np.mean(contrast),np.max(contrast),tone_mean
        out[3],out[4]=np.mean((contrast>=6.) & (contours>=5.)),edge/ns
        out[5],out[6]=conc/ns,width/ns
        out[7],out[8]=(ridge.max()-ridge.min())*HZ,direction*HZ
        out[9],out[10],out[11]=abs(direction)/max(1.,var),curvature*HZ/max(1,ns-2),var*HZ/max(1,ns-1)
        out[12],out[13]=harm/ns,harm_on/ns
        out[14],out[15]=stats[0,0],stats[1,0]
        out[16],out[17]=np.max(maxima),np.mean(maxima)
        early,late=np.mean(contours[:nseg]),np.mean(contours[-nseg:])
        out[18],out[19],out[20]=early-stats[0,0],late-stats[1,0],early-late
        out[21],out[22]=rough/max(1,ns-1),peak_i/max(1,ns-1)
        out[23]=(np.mean(ridge[-nseg:])-np.mean(ridge[:nseg]))*HZ
        out[24],out[25],out[26]=np.mean(broad_in),np.max(broad_in),synch/ns
        out[27],out[28]=broad_in[peak_i],simultaneous/ns
        out[29],out[30]=stats[0,1],stats[1,1]
        out[31],out[32]=np.mean(broad_in[:nseg])-stats[0,1],np.mean(broad_in[-nseg:])-stats[1,1]
        out[33]=(idx[broad_i]-idx[peak_i])*DT
        out[34],out[35]=stats[1,3]-np.max(maxima),stats[1,0]-stats[1,1]
        out[37]=flux/(max(1,ns-1)*(hi-lo))
        out[38]=np.mean(bg[idx[0],lo:hi])-np.mean(bg[idx[ns-1],lo:hi])
        out[39]=warm/ns
        # Store a soft one-channel patch. Max within each cell preserves
        # narrow or slightly shifted contours in wide proposal boxes.
        pad=max(2,(hi-lo)//9)
        left, right=max(4,lo-pad),min(488,hi+pad)
        nonzero=0
        for t0 in range(NT):
            q0=max(valid_a,min(valid_b-1,a+int((b-a)*(t0-1)/(NT-2))))
            q1=min(valid_b,max(q0+1,a+int(np.ceil((b-a)*t0/(NT-2)))))
            for f0 in range(NF):
                f1=left+int((right-left)*f0/NF)
                f2=max(f1+1,left+int(np.ceil((right-left)*(f0+1)/NF)))
                v=-20.
                for t in range(q0,q1):
                    for f in range(f1,f2):
                        v=max(v, .7*z[t,f]+.6*side[t,f]-.40*broad[t])
                patches[i,t0*NF+f0]=np.int8(np.rint(max(-12.,min(36.,v))*3))
                nonzero+=v>=7
        out[36]=nonzero/(NT*NF)
    return matrix,patches


def extract(record, region, pools, reader_type):
    split = np.cumsum([0]+[len(p) for p in pools])
    boxes=np.concatenate(pools)
    matrix=np.empty((len(boxes),len(NAMES)),np.float32)
    patches=np.empty((len(boxes),NT*NF),np.int8)
    if len(boxes):
        order=np.argsort(boxes[:,6],kind="stable")
        centers=boxes[order,6].clip(0,(region.end-1)/SR)
        with sf.SoundFile(record.path) as stream:
            reader=reader_type(record,region,stream)
            if stream.samplerate!=SR or stream.frames!=record.frames or stream.channels!=1:
                raise ValueError(f"Audio geometry changed: {record.key}")
            for start in range(0,record.frames,CORE):
                stop=min(start+CORE,record.frames)
                left,right=np.searchsorted(centers,(start/SR,stop/SR))
                if left==right:
                    continue
                indices=order[left:right]
                origin=start-HALO
                n=(stop+HALO-origin+HOP-1)//HOP
                pcm=reader.read(origin-FFT//2, origin+(n-1)*HOP+FFT//2)
                matrix[indices],patches[indices]=measure(*spectrogram(pcm),boxes[indices],origin,record.frames)
        if not np.isfinite(matrix).all():
            raise ValueError(f"Nonfinite features: {record.key}")
    return [Measure(matrix[a:b],patches[a:b]) for a,b in zip(split[:-1],split[1:],strict=True)]
