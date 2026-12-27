from det import *
import sys
from scipy.ndimage import uniform_filter1d
def feats(x,fs_in_20k):
    out={}
    for name,(lo,hi) in (('lo',(100,1000)),('mid',(1000,2500)),('hi',(2500,3800))):
        out[name]=ss.sosfiltfilt(ss.butter(4,[lo,hi],'bandpass',fs=8000,output='sos'),x)
    return out
def envn(x):   # onset-strength envelope at 1 kHz: log envelope minus its running mean
    e=uniform_filter1d(x**2,40)[::8]
    l=np.log(e+np.percentile(e,20)+1e-20); l-=uniform_filter1d(l,1000)
    return np.clip(l,-3,6)
def analyse(h5):
    with h5py.File(h5) as h:
        S=h['start'][:3].astype(float); E=h['end'][:3].astype(float); e0=h.attrs['end_t0']
    x,t,_=camaudio(h5[:-3]+'.mka'); y,_=dehum(x)
    wfy,_=whiten_filter(y); yw=wfy(y); fy=feats(y,0)
    maxlag=30.0
    tot={k:None for k in ('env_lo','env_mid','env_hi','wave')}
    for H,t0 in ((S,0.0),(E,e0)):
        for ch in H:
            r=ss.resample_poly(ch,2,5); fr=feats(r,0)
            wf,_=whiten_filter(r); rw=wf(r)
            i0=np.searchsorted(t,t0-maxlag); i1=min(np.searchsorted(t,t0+len(r)/8000+maxlag),len(y))
            def xc(cam,rec,fs):
                pad=np.zeros(int(2*maxlag*fs)+len(rec))
                a=int(round((t0-maxlag)*fs)); n=len(pad)
                s0=max(a,0); s1=min(a+n,len(cam)); pad[s0-a:s1-a]=cam[s0:s1]
                c=ss.correlate(pad,rec,mode='valid',method='fft')   # lag index 0 = -maxlag
                return c[:int(2*maxlag*fs)+1]
            for k,cam_,rec_,fs in [(f'env_{b}',envn(fy[b]),envn(fr[b]),1000) for b in fy]+[('wave',yw,rw,8000)]:
                c=xc(cam_,rec_-rec_.mean(),fs); c=c-np.median(c); c/=(np.median(np.abs(c))*1.4826+1e-20)
                if k=='wave': c=np.abs(c)
                tot[k]=c if tot[k] is None else tot[k]+c
    res={}
    for k,c in tot.items():
        fs=8000 if k=='wave' else 1000
        c=c/np.sqrt(6) if k!='wave' else c/6
        lags=np.arange(len(c))/fs-maxlag
        b=best(lags,c,excl=0.3); res[k]=b
        # near the true window
        m=(lags>-2)&(lags<1); res[k+'_near']=best(lags[m],c[m],excl=0.1)
    return res
if __name__=="__main__":
    for h5 in sorted(glob.glob(f'{C}/*/*.h5')):
        sid=h5.split('/')[-2]
        if sid not in sys.argv[1:]: continue
        r=analyse(h5)
        print(sid,os.path.basename(h5)[9:17],' | '.join(f"{k} {v['lag']:+.3f} z{v['z']:.1f} r{v['ratio']:.2f}" for k,v in r.items() if not k.endswith('near')),flush=True)
