import sys, pickle; sys.path.insert(0,'/tmp/claude-1000/s/794948768427/scratchpad/old')
from lib import *
from meas import parab
cache=pickle.load(open('/tmp/claude-1000/s/794948768427/scratchpad/old/cache20k.pkl','rb'))
names=list(cache)
def tone_params(f,fc,search):
    """center (energy centroid), duration T of the Hann burst, carrier frequency, from the clean flac channel"""
    y=bp(f,FS,fc-150,fc+150); a=ss.hilbert(y); e=np.abs(a)
    i0,i1=int(search[0]*FS),int(search[1]*FS); k=i0+int(np.argmax(e[i0:i1])); w=slice(k-int(0.3*FS),k+int(0.3*FS))
    t=np.arange(w.start,w.stop)/FS; e2=e[w]**2; t0=(t*e2).sum()/e2.sum()
    half=e[w]>0.5*e[w].max(); fwhm=t[half][-1]-t[half][0]; T=2*fwhm
    m=e[w]>0.3*e[w].max(); ph=np.unwrap(np.angle(a[w][m])); tt=t[m]; f0=np.polyfit(tt,ph,1)[0]/(2*np.pi)
    return t0,T,f0
def template(T,f0):
    n=int(T*FS); tt=(np.arange(n)-n/2)/FS; return np.hanning(n)*np.exp(2j*np.pi*f0*tt)
def mf_time(sig,tsig0,t_exp,tmpl,half_search=1.5,pre_bw=None,fc=None):
    """matched filter of 'sig' (sampled at FS, first sample time tsig0) against the complex template; returns centre time of the best match"""
    x=sig
    if pre_bw: x=bp(sig,FS,fc-pre_bw,fc+pre_bw)
    a=ss.hilbert(x) if False else x.astype(complex)   # template is complex; correlate real signal with complex template -> analytic response
    i0=int((t_exp-half_search-tsig0)*FS); i1=int((t_exp+half_search-tsig0)*FS); seg=x[i0:i1].astype(complex)
    c=ss.correlate(seg,tmpl,mode='valid',method='fft')
    mag=np.abs(c); k=int(np.argmax(mag)); kf=parab(mag,k)
    centre=tsig0+(i0+kf+len(tmpl)/2)/FS
    return float(centre),float(mag[k]/ (np.median(mag)+1e-12))
if __name__=='__main__':
    rows={}
    for n in names:
        f,v,tv=cache[n]; Tf=len(f)/FS
        P={}
        for ev,fc,search in (('start',3000,(0,30)),('end',2000,(Tf-90,Tf))):
            t0,T,f0=tone_params(f,fc,search); P[ev]=(t0,T,f0)
        print(n,"flac burst params:",{k:(round(a,4),round(b,4),round(c,2)) for k,(a,b,c) in P.items()})
        # self-check: matched filter on the flac itself recovers its own centre
        for ev,fc in (('start',3000),('end',2000)):
            t0,T,f0=P[ev]; tm=template(T,f0); c,snr=mf_time(f,0.0,t0,tm,0.3,pre_bw=150,fc=fc); print(f"   self-check {ev}: MF centre - envelope centroid = {1e3*(c-t0):+.3f} ms (snr {snr:.0f})")
        # coarse expected offset from video env peak
        for bw in (30,60,100,200,400):
            r={}
            for ev,fc in (('start',3000),('end',2000)):
                t0,T,f0=P[ev]; tm=template(T,f0)
                yv=bp(v,FS,fc-150,fc+150); evv=env(yv); i0=int(max(t0-3.5-tv[0],0)*FS); i1=int(min(t0+0.5-tv[0],len(v)/FS)*FS)
                jc=i0+int(np.argmax(evv[i0:i1])); tc=tv[jc]   # coarse video centre
                c,snr=mf_time(v,tv[0],tc,tm,0.4,pre_bw=bw,fc=fc); r[ev]=(c-t0,snr)
            d=r['end'][0]-r['start'][0]; ppm=1e6*d/(P['end'][0]-P['start'][0])
            print(f"   pre-filter ±{bw:3d} Hz: offset start {r['start'][0]:+.4f} (snr {r['start'][1]:.0f})  end {r['end'][0]:+.4f} (snr {r['end'][1]:.0f})  end-start {1e3*d:+6.1f} ms -> {ppm:+6.1f} ppm")
