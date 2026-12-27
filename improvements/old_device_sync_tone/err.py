# timing error of the matched filter on real camera sound: add a 0.25 s Hann burst at a known time and strength, run the rule
from det import *
rng=np.random.default_rng(1); rows=[]
recs=[h for h in sorted(glob.glob(f'{C}/*/*.h5')) if '2021-05-20b' not in h]
for h5 in recs:
    x,t,_=camaudio(h5[:-3]+'.mka')
    v=ss.resample_poly(x,5,2); dur=len(v)/FS
    if dur<200: continue
    for fc in (3000,2000):
        for c in rng.uniform(70,dur-100,3):
            a=int((c-31)*FS); seg=v[a:a+62*FS].copy(); tm=template(0.25,fc,FS); m=len(tm)
            noise=np.median(np.abs(corr_valid(bp(seg,fc),tm)))
            phase=np.exp(1j*rng.uniform(0,2*np.pi))
            # amplitude that would give about this SNR
            target=rng.uniform(3,30); A=target*noise/np.sum(np.hanning(m)**2)
            off=rng.uniform(-2,1); i=int(round((31+off)*FS))-m//2
            seg[i:i+m]+=A*np.real(tm*phase)
            cc=np.abs(corr_valid(bp(seg,fc),tm)); lag=(np.arange(len(cc))+m/2)/FS-31; keep=np.abs(lag)<=30
            cc=cc[keep]; lag=lag[keep]; k=int(np.argmax(cc)); far=np.abs(np.arange(len(cc))-k)>int(.2*FS)
            est=np.interp(parab(cc,k),np.arange(len(lag)),lag)
            rows.append((cc[k]/np.median(cc),cc[k]/cc[far].max(),est-((i+m/2)/FS-31),est))
R=np.array(rows); np.save('err.npy',R)
snr,ratio,e,est=R.T
for name,m in {'current (SNR>=8, ratio>=2.5)':(snr>=8)&(ratio>=2.5),'faint only (ratio>=2.5, SNR 4-8, |off|<=5)':(snr>=4)&(snr<8)&(ratio>=2.5)&(np.abs(est)<=5),
               'agreeing start (SNR>=4, ratio<2.5 or SNR<8)':(snr>=4)&~((snr>=8)&(ratio>=2.5))&(np.abs(e)<0.066)}.items():
    a=np.abs(e[m])*1000
    print(f'{name}: n={m.sum()} of {len(R)}; |error| median {np.median(a):.1f} ms, 95% {np.percentile(a,95):.1f} ms, max {a.max():.1f} ms; over 100 ms: {np.sum(a>100)}')
