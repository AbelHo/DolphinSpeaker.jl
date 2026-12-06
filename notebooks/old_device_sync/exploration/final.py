import sys, pickle, json; sys.path.insert(0,'/tmp/claude-1000/s/794948768427/scratchpad/old')
from lib import *
from meas import parab
cache=pickle.load(open('/tmp/claude-1000/s/794948768427/scratchpad/old/cache20k.pkl','rb')); names=list(cache)
rng=np.random.default_rng(0)
def tone_params(f,fc,search):
    y=bp(f,FS,fc-150,fc+150); a=ss.hilbert(y); e=np.abs(a)
    i0,i1=int(search[0]*FS),int(search[1]*FS); k=i0+int(np.argmax(e[i0:i1])); w=slice(k-int(0.3*FS),k+int(0.3*FS))
    t=np.arange(w.start,w.stop)/FS; half=e[w]>0.5*e[w].max(); T=2*(t[half][-1]-t[half][0])
    m=e[w]>0.3*e[w].max(); f0=np.polyfit(t[m],np.unwrap(np.angle(a[w][m])),1)[0]/(2*np.pi)
    return float(t[half][0]+ (t[half][-1]-t[half][0])/2),T,f0
def template(T,f0,part='full'):
    n=int(round(T*FS)); tt=(np.arange(n)-n/2)/FS; w=np.hanning(n)
    if part=='first': w=w*(tt<0)
    if part=='second': w=w*(tt>=0)
    return w*np.exp(2j*np.pi*f0*tt)
def mf(sig,tsig0,t_exp,tmpl,half=0.4):
    i0=int((t_exp-half-tsig0)*FS); i1=int((t_exp+half-tsig0)*FS); seg=sig[i0:i1].astype(complex)
    c=np.abs(ss.correlate(seg,tmpl,mode='valid',method='fft')); k=int(np.argmax(c)); kf=parab(c,k)
    return tsig0+(i0+kf+len(tmpl)/2)/FS, float(c[k]), float(np.median(c))
out={}
for n in names:
    f,v,tv=cache[n]; Tf=len(f)/FS; R={}
    for ev,fc,search in (('start',3000,(0,30)),('end',2000,(Tf-90,Tf))):
        t0,T,f0=tone_params(f,fc,search); tm=template(T,f0)
        xf=bp(f,FS,fc-100,fc+100); xv=bp(v,FS,fc-100,fc+100)
        cf,_,_=mf(xf,0.0,t0,tm,0.3)                       # reference: MF on the clean flac channel
        evv=env(xv); i0=int(max(t0-3.5-tv[0],0)*FS); i1=int(min(t0+0.5-tv[0],len(v)/FS)*FS); tc=tv[i0+int(np.argmax(evv[i0:i1]))]
        cv,pk,med=mf(xv,tv[0],tc,tm,0.4)
        # half-template consistency (first/second half of the burst) - distortion diagnostic; centre implied by each half
        h={}
        for part in ('first','second'):
            th=template(T,f0,part); cfh,_,_=mf(xf,0.0,t0,th,0.3); cvh,_,_=mf(xv,tv[0],cv,th,0.15); h[part]=cvh-cfh
        # Monte Carlo: inject the (scaled) template into noise-only video audio, measure timing error of the MF
        amp=pk/np.sum(np.hanning(len(tm))**2*1.0)*1.0   # least-squares amplitude of the template at the peak
        errs=[]
        tlo,thi=(60,Tf-120)  # noise-only region of the video audio (no tones)
        for _ in range(150):
            tinj=rng.uniform(tlo,thi); j=int((tinj-tv[0])*FS); seg=np.zeros(len(tm)+1); 
            noise=xv.copy() if False else None
            a0=j-int(0.8*FS); a1=j+int(0.8*FS); y=xv[a0:a1].copy()
            ctr=int(0.8*FS)  # burst centre index inside y
            kk=ctr-len(tm)//2; y[kk:kk+len(tm)]+=np.real(tm)*amp
            c,_,_=mf(y,0.0,ctr/FS,tm,0.35); errs.append(c-ctr/FS)
        errs=np.array(errs)
        R[ev]=dict(t_flac=cf,t_video=cv,offset=cv-cf,snr=pk/med,T=T,f0=f0,half_first=h['first'],half_second=h['second'],mc_sd=float(errs.std()),mc_mean=float(errs.mean()),mc_p95=float(np.percentile(np.abs(errs),95)))
    R['drift_ppm']=1e6*(R['end']['offset']-R['start']['offset'])/(R['end']['t_flac']-R['start']['t_flac']); R['dt']=R['end']['t_flac']-R['start']['t_flac']
    out[n]=R
    s,e=R['start'],R['end']
    print(f"{n}: start off {s['offset']:+.5f} end off {e['offset']:+.5f} diff {1e3*(e['offset']-s['offset']):+6.2f} ms over {R['dt']:.1f}s => {R['drift_ppm']:+6.1f} ppm | snr {s['snr']:.0f}/{e['snr']:.0f} | MC sd {1e3*s['mc_sd']:.2f}/{1e3*e['mc_sd']:.2f} ms (bias {1e3*s['mc_mean']:+.2f}/{1e3*e['mc_mean']:+.2f}) | half-template shift first/second: start {1e3*s['half_first']:+.2f}/{1e3*s['half_second']:+.2f} end {1e3*e['half_first']:+.2f}/{1e3*e['half_second']:+.2f} ms")
json.dump(out,open('/tmp/claude-1000/s/794948768427/scratchpad/old/final.json','w'),indent=1)
d=np.array([out[n]['drift_ppm'] for n in names]); print("drift ppm per recording",np.round(d,1).tolist(),"mean %.1f SD %.1f"%(d.mean(),d.std(ddof=1)))
