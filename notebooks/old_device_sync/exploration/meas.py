import sys; sys.path.insert(0,'/tmp/claude-1000/s/794948768427/scratchpad/old')
from lib import *
def parab(c,i):
    if i<=0 or i>=len(c)-1: return float(i)
    a,b,d=c[i-1],c[i],c[i+1]; den=a-2*b+d
    return i+(0.5*(a-d)/den if den!=0 else 0.0)
def xcorr_lag(a,b,fs,maxlag_s=None):
    """lag (s) such that b(t) ~ a(t - lag)  i.e. b is a delayed by lag; positive lag: b later than a. returns lag, peak, corr array, lags"""
    a=a-a.mean(); b=b-b.mean()
    c=ss.correlate(b,a,mode='full',method='fft'); lags=(np.arange(len(c))-(len(a)-1))/fs
    na=np.sqrt((a**2).sum()); 
    c=c/(na*np.sqrt((b**2).sum())+1e-30)
    if maxlag_s is not None:
        m=np.abs(lags)<=maxlag_s; c2=np.where(m,c,-np.inf)
    else: c2=c
    i=int(np.argmax(c2)); fi=parab(c,i)
    return float(np.interp(fi,np.arange(len(lags)),lags)),float(c[i]),c,lags
def onset50(e,t,frac=0.5):
    k=int(np.argmax(e>frac*e.max())); 
    if k==0: return float(t[0])
    # linear interpolation of the crossing
    y0,y1=e[k-1],e[k]; thr=frac*e.max(); return float(t[k-1]+(thr-y0)/(y1-y0)*(t[k]-t[k-1]))
def measure(flac_path,mkv_path,band_start=(2800,3200),band_end=(1800,2200)):
    f,nraw=load_flac_ch4(flac_path); Tf=len(f)/FS
    v8,pts,ns=load_video_audio(mkv_path)
    gaps=np.diff(pts); regular=bool(np.allclose(gaps,0.04,atol=1e-6)) if len(gaps) else True
    tv8=pts[0]+np.arange(len(v8))/8000.0   # valid if regular
    v=ss.resample_poly(v8,5,2); tv=pts[0]+np.arange(len(v))/FS
    out=dict(T_flac=Tf,T_video=len(v8)/8000+pts[0],pts_regular=regular,n_audio_frames=len(pts),max_gap=float(gaps.max()) if len(gaps) else 0.0)
    ev={}
    for name,band,(w0,w1) in (('start',band_start,(0.0,30.0)),('end',band_end,(Tf-90.0,Tf))):
        yf=bp(f,FS,*band); ef=env(yf)
        i0,i1=int(w0*FS),int(min(w1,Tf)*FS); k=i0+int(np.argmax(ef[i0:i1])); tf=k/FS
        yv=bp(v,FS,*band); evv=env(yv)
        # video burst: search whole file for env peak in the equivalent window shifted by up to +-3 s
        j0,j1=int(max(w0-3,0)*FS),int(min(w1+3,out['T_video'])*FS); j=j0+int(np.argmax(evv[j0:j1])); tvp=tv[j]
        # envelope-based
        a=slice(k-int(0.3*FS),k+int(0.5*FS)); Ef=ef[a]; tfw=np.arange(a.start,a.stop)/FS
        b=slice(j-int(0.3*FS)-int(0.5*FS),j+int(0.5*FS)+int(0.5*FS)); Ev=evv[b]
        lagE,pE,_,_=xcorr_lag(Ef,Ev,FS)           # lag relative to window starts
        offE=(tv[b.start]-tfw[0])+lagE
        # waveform-based, carrier phase; restrict to +-half-period of envelope lag... use +-5 ms around envelope result
        Wf=yf[a]; Wv=yv[b]
        lagW,pW,cW,lagsW=xcorr_lag(Wf,Wv,FS)
        # choose the correlation maximum nearest to the envelope lag within +-3 ms
        m=np.abs(lagsW-lagE)<=0.003; i=np.where(m)[0][int(np.argmax(cW[m]))]; lagWr=float(np.interp(parab(cW,i),np.arange(len(lagsW)),lagsW)); offW=(tv[b.start]-tfw[0])+lagWr
        # threshold onset (50%) each
        tf50=onset50(ef[k-int(0.3*FS):k+int(0.3*FS)],np.arange(k-int(0.3*FS),k+int(0.3*FS))/FS)
        tv50=onset50(evv[j-int(0.3*FS):j+int(0.3*FS)],tv[j-int(0.3*FS):j+int(0.3*FS)])
        ev[name]=dict(t_flac_peak=tf,t_vid_peak=float(tvp),off_T50=tv50-tf50,off_E=offE,off_W=offW,peak_E=pE,peak_W=float(cW[i]),
                      snr_flac=float(ef[k]/ (np.median(ef[i0:i1])+1e-9)),snr_vid=float(evv[j]/(np.median(evv[j0:j1])+1e-9)),
                      t_flac_on50=tf50,t_vid_on50=tv50)
    # impulse at the start (broadband)
    i1=int(30*FS); ki=int(np.argmax(np.abs(f[:i1]))); ti=ki/FS
    hp=ss.sosfiltfilt(ss.butter(2,300,btype='high',fs=FS,output='sos'),v)
    # video impulse near expected: ti + off_E(start) +- 0.2
    exp=ti+ev['start']['off_E']; jj0,jj1=int((exp-0.3)*FS),int((exp+0.3)*FS); kj=jj0+int(np.argmax(np.abs(hp[jj0:jj1])))
    ev['impulse']=dict(t_flac=ti,t_vid=float(tv[kj]),off_P=float(tv[kj]-ti),amp_f=float(abs(f[ki])),amp_v=float(abs(hp[kj])))
    out.update(ev); return out
if __name__=='__main__':
    D=Path("/media/spin/anas2/data/calf/upload/Two-way/Two-way_2males_06_10_2025/Old_device")
    r=measure(D/"20251006_14.27.56_log.flac",D/"20251006_14.27.56_log.mkv"); print(json.dumps(r,indent=1))
