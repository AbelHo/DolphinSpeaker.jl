import h5py,numpy as np,glob,os,subprocess
import scipy.signal as ss
from scipy.ndimage import median_filter
C=os.environ.get('OLDSYNC_CACHE','cache')   # the folder extract.py wrote
def cam(mka):
    r=subprocess.run(['ffmpeg','-v','error','-i',mka,'-ac','1','-f','s16le','-'],capture_output=True)
    return np.frombuffer(r.stdout,'<i2').astype(float)/32768
def mains(x):
    # fundamental from the strongest of harmonics 3..15
    n=min(len(x),1<<21); X=np.abs(np.fft.rfft(x[:n]*np.hanning(n),1<<23)); df=8000/(1<<23)
    best=None
    for f in np.arange(49.90,50.10,0.0005):
        k=np.arange(1,30)
        s=X[np.round(k*f/df).astype(int)].sum()
        if best is None or s>best[0]: best=(s,f)
    return best[1]
def dehum(x,f0=None,K=40):
    f0=f0 or mains(x); T=8000/f0
    t=np.arange(len(x),dtype=float); out=np.empty_like(x)
    ns=np.arange(-K,K+1)
    for i0 in range(0,len(x),80000):
        tt=t[i0:i0+80000]
        M=np.empty((len(ns),len(tt)),np.float32)
        for j,n in enumerate(ns):
            q=tt+n*T
            q=np.where(q<0,q+(2*K+1)*T,q); q=np.where(q>len(x)-1,q-(2*K+1)*T,q)
            M[j]=np.interp(q,t,x)
        out[i0:i0+80000]=x[i0:i0+80000]-np.median(M,axis=0)
    return out,f0
