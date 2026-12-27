import h5py,numpy as np,glob,os,subprocess,re,sys,pickle
import scipy.signal as ss
from lib import dehum, C
FS=20000
ASHOW=re.compile(r"pts_time:\s*(-?[0-9.]+(?:e[-+]?[0-9]+)?).*?nb_samples:\s*([0-9]+)")
def camaudio(mka):
    r=subprocess.run(['ffmpeg','-hide_banner','-v','info','-nostdin','-nostats','-copyts','-i',mka,'-map','0:a:0','-af','ashowinfo','-ac','1','-f','s16le','-'],capture_output=True)
    x=np.frombuffer(r.stdout,'<i2').astype(float)/32768
    rows=ASHOW.findall(r.stderr.decode('utf-8','replace'))
    pts=np.array([float(a) for a,_ in rows]); ns=np.array([int(b) for _,b in rows])
    rate=8000
    ok=ns.sum()==len(x); starts=np.concatenate([[0],np.cumsum(ns)[:-1]])
    regular=ok and np.all(np.abs(np.diff(pts)-ns[:-1]/rate)<=1e-5)
    gaps=0 if regular else int(np.sum(np.abs(np.diff(pts)-ns[:-1]/rate)>1e-5)) if ok else -1
    if regular or not ok: t=pts[0]+np.arange(len(x))/rate
    else:
        idx=np.arange(len(x)); k=np.clip(np.searchsorted(starts,idx,side='right')-1,0,len(starts)-1); t=pts[k]+(idx-starts[k])/rate
    return x,t,gaps
def parab(c,i):
    if i<=0 or i>=len(c)-1: return float(i)
    a,b,d=c[i-1],c[i],c[i+1]; den=a-2*b+d
    return i+(0.5*(a-d)/den if den else 0.0)
def bp(x,fc,half=150,fs=FS):
    return ss.sosfiltfilt(ss.butter(4,[fc-half,fc+half],'bandpass',fs=fs,output='sos'),x)
def find_burst(seg,ts0,fc):
    an=ss.hilbert(bp(seg,fc)); e=np.abs(an); e[:1000]=0; e[-1000:]=0; k=int(np.argmax(e)); ratio=e[k]/(np.median(e)+1e-12)
    w=slice(max(k-6000,0),min(k+6000,len(e))); t=ts0+np.arange(w.start,w.stop)/FS; ew=e[w]
    half=np.flatnonzero(ew>0.5*ew.max()); fwhm=t[half[-1]]-t[half[0]]
    m=np.flatnonzero(ew>0.3*ew.max()); ph=np.unwrap(np.angle(an[w][m])); tb=t[m]-t[m].mean()
    f0=np.sum(tb*(ph-ph.mean()))/np.sum(tb**2)/2/np.pi
    t0=t[half[0]]+fwhm/2; T=2*fwhm
    valid=bool(ratio>=30 and 0.15<=T<=0.40 and abs(f0-fc)<=15)
    return dict(valid=valid,t0=t0,T=T,f0=f0,ratio=float(ratio))
def template(T,f0,fs):
    n=int(round(T*fs)); tt=(np.arange(n)-n/2)/fs
    return np.hanning(n)*np.exp(2j*np.pi*f0*tt)
def corr_valid(seg,tm):
    return ss.fftconvolve(seg,np.conj(tm[::-1]),mode='valid')
def current_rule(vx20,vt20,rec,rt0,b,fc,search=30.0):
    tm=template(b['T'],b['f0'],FS); m=len(tm)
    def centre(x,tarr,half):
        i0=np.searchsorted(tarr,b['t0']-half); i1=np.searchsorted(tarr,b['t0']+half)
        c=np.abs(corr_valid(x[i0:i1].astype(complex),tm)); k=int(np.argmax(c))
        far=np.abs(np.arange(len(c))-k)>int(.2*FS)
        pos=i0+parab(c,k)+m/2
        return float(np.interp(pos,np.arange(len(tarr)),tarr)),c[k],np.median(c),(c[k]/c[far].max() if far.any() else np.nan)
    i0=max(int(round((b['t0']-2-rt0)*FS)),0); i1=min(int(round((b['t0']+2-rt0)*FS)),len(rec))
    rt=rt0+np.arange(i0,i1)/FS
    cf=centre(bp(rec[i0:i1],fc),rt,0.3)[0]
    a=np.searchsorted(vt20,b['t0']-search-1); z=np.searchsorted(vt20,b['t0']+search+1)
    cv,pk,med,ratio=centre(bp(vx20[a:z],fc),vt20[a:z],search)
    return dict(t_rec=cf,t_cam=cv,offset=cv-cf,snr=float(pk/med),ratio=float(ratio))

def local_rms(c2,w):
    # robust local noise: running median of |c|^2 in blocks, interpolated
    step=w//4; idx=np.arange(0,len(c2),step)
    med=np.array([np.median(c2[max(i-w//2,0):i+w//2]) for i in idx])
    return np.sqrt(np.interp(np.arange(len(c2)),idx,med)/np.log(2))+1e-30

def score_lags(y,vt,s,s_ref_t,search):
    """|correlation| of camera y (8 kHz, times vt) with template s whose reference point is s_ref samples in (recorder time s_ref_t);
    returns lags (camera time - recorder time) and the z score (|c| / local rms)."""
    tmpl,ref,tr=s
    a=max(np.searchsorted(vt,tr-search-1),0); z=np.searchsorted(vt,tr+search+1+len(tmpl)/8000)
    c=corr_valid(y[a:z].astype(complex) if np.iscomplexobj(tmpl) else y[a:z],tmpl)
    c=np.abs(c) if np.iscomplexobj(c) else np.abs(ss.hilbert(c))
    lags=vt[a:a+len(c)]+ref/8000-tr
    zz=c/local_rms(c**2,8000*6)
    start_t=vt[a:a+len(c)]
    m=(np.abs(lags)<=search)&(start_t>vt[0]+1.0)&(start_t<vt[-1]-1.0-len(tmpl)/8000)
    return lags[m],zz[m]
def best(lags,z,excl=0.3):
    k=int(np.argmax(z)); far=np.abs(lags-lags[k])>excl
    pos=parab(z,k); lag=np.interp(pos,np.arange(len(lags)),lags)
    return dict(lag=float(lag),z=float(z[k]),ratio=float(z[k]/z[far].max()))

def whiten_filter(y,nper=2048):
    f,P=ss.welch(y,8000,nperseg=nper,average='median')
    from scipy.ndimage import median_filter
    g=1/np.sqrt(np.maximum(median_filter(P,9),1e-14))
    g[f<80]=0; g[f>3900]=0
    def apply(x):
        n=len(x); N=1<<int(np.ceil(np.log2(n+8192)))
        X=np.fft.rfft(x,N); F=np.fft.rfftfreq(N,1/8000)
        return np.fft.irfft(X*np.interp(F,f,g),N)[:n]
    return apply,g.max()

def clean_rec(r):
    r=r-np.median(r); n=1000; w=0.5-0.5*np.cos(np.pi*np.arange(n)/n); r[:n]*=w; r[-n:]*=w[::-1]; return r
def analyse(h5):
    with h5py.File(h5) as h:
        R={'start':clean_rec(h['start'][3].astype(float)),'end':clean_rec(h['end'][3].astype(float))}; e0=h.attrs['end_t0']; dur=h.attrs['duration_s']
        rms4=[float(h['start'][i].std()) for i in range(4)]
    x,t,gaps=camaudio(h5[:-3]+'.mka')
    vx20=ss.resample_poly(x,5,2); vt20=np.interp(np.arange(len(vx20))*0.4,np.arange(len(t)),t)
    y,f0m=dehum(x); wf,_=whiten_filter(y); yw=wf(y)
    out=dict(dur=dur,gaps=gaps,mains=f0m,cam_rms=float(x.std()),cam_rms_dehum=float(y.std()),ch4_rms=rms4[3],clip=float(np.mean(np.abs(x)>0.98*np.abs(x).max())),cam_max=float(np.abs(x).max()))
    for part,fc,t00,sw in (('start',3000,0.0,30),('end',2000,e0,None)):
        rec=R[part]
        seg=rec[:30*FS] if part=='start' else rec
        b=find_burst(seg,t00,fc); d=dict(burst=b)
        out[part]=d
        if not b['valid']: continue
        d['current']=current_rule(vx20,vt20,rec,t00,b,fc)
        tr=d['current']['t_rec']
        # tone after hum removal, local-noise normalised
        tm=template(b['T'],b['f0'],8000)
        lags,z=score_lags(y,t,(tm,len(tm)/2,tr),None,30.0)
        d['tone']=best(lags,z); d['tone_curve']=(lags.astype(np.float32),z.astype(np.float32))
        # full sync signal (pulse + burst for the start), whitened
        lo=tr-0.45 if part=='start' else tr-0.2; hi=tr+0.17
        i0=int(round((lo-t00)*FS)); i1=int(round((hi-t00)*FS))
        s=ss.resample_poly(rec[i0:i1],2,5); pad=np.concatenate([np.zeros(4000),s,np.zeros(4000)])
        sw_=wf(pad)[4000-400:4000+len(s)+400]
        lags,z=score_lags(yw,t,(sw_,(tr-lo)*8000+400,tr),None,30.0)
        d['full']=best(lags,z); d['full_curve']=(lags.astype(np.float32),z.astype(np.float32))
    return out

if __name__=="__main__":
    out_dir=sys.argv[1]; os.makedirs(out_dir,exist_ok=True)
    for h5 in sorted(glob.glob(f'{C}/*/*.h5')):
        sid=h5.split('/')[-2]; stem=os.path.basename(h5)[:-3]; p=f'{out_dir}/{sid}__{stem}.pkl'
        if os.path.exists(p) or (len(sys.argv)>2 and sid not in sys.argv[2:]): continue
        o=analyse(h5); o['sid']=sid; o['stem']=stem
        pickle.dump(o,open(p,'wb'))
        def f(d,k):
            if k not in d: return '-'
            v=d[k]; return f"{v.get('offset',v.get('lag')):+.3f}/{v.get('snr',v.get('z')):.1f}/{v['ratio']:.2f}"
        print(sid,stem[9:17],f"{o['dur']:.0f}s",' | '.join(f"{p_}: cur {f(o[p_],'current')} tone {f(o[p_],'tone')} full {f(o[p_],'full')}" for p_ in ('start','end')),flush=True)
