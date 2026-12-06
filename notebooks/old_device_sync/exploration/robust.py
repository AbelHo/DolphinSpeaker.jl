import sys; sys.path.insert(0,'/tmp/claude-1000/s/794948768427/scratchpad/old')
from meas import *
D=Path("/media/spin/anas2/data/calf/upload/Two-way/Two-way_2males_06_10_2025/Old_device")
names=["20251006_14.27.56_log","20251006_14.33.57_log","20251006_14.39.58_log","20251006_14.45.59_log","20251006_14.52.00_log"]
import pickle
cache={}
for n in names:
    f,_=load_flac_ch4(D/f"{n}.flac"); v8,pts,ns=load_video_audio(D/f"{n}.mkv"); v=ss.resample_poly(v8,5,2); tv=pts[0]+np.arange(len(v))/FS
    cache[n]=(f,v,tv)
pickle.dump(cache,open('/tmp/claude-1000/s/794948768427/scratchpad/old/cache20k.pkl','wb'))
def est(f,v,tv,center,bw,order,half=0.4):
    """E and W offsets for a tone at nominal 'center' Hz using band center+-bw"""
    out={}
    Tf=len(f)/FS
    return out
def one(f,v,tv,fc,bw,order,win,searchflac,expected_off):
    yf=bp(f,FS,fc-bw,fc+bw,order); ef=env(yf); i0,i1=int(searchflac[0]*FS),int(searchflac[1]*FS); k=i0+int(np.argmax(ef[i0:i1]))
    yv=bp(v,FS,fc-bw,fc+bw,order); evv=env(yv)
    # video region around expected position +-1.5 s
    tc=k/FS+expected_off; j0,j1=int((tc-1.5-tv[0])*FS),int((tc+1.5-tv[0])*FS); jc=j0+int(np.argmax(evv[j0:j1]))
    a=slice(k-int(win*FS),k+int(win*FS)); b=slice(jc-int(win*FS)-int(0.5*FS),jc+int(win*FS)+int(0.5*FS))
    lagE,_,_,_=xcorr_lag(ef[a],evv[b],FS); offE=(tv[b.start]-a.start/FS)+lagE
    lagW,_,cW,lagsW=xcorr_lag(yf[a],yv[b],FS); m=np.abs(lagsW-lagE)<=0.003; i=np.where(m)[0][int(np.argmax(cW[m]))]
    offW=(tv[b.start]-a.start/FS)+float(np.interp(parab(cW,i),np.arange(len(lagsW)),lagsW))
    return offE,offW
for n in names:
    f,v,tv=cache[n]; Tf=len(f)/FS
    exp_start=measure.__defaults__ and None
    # coarse expected offset from the default method
    s0=one(f,v,tv,3000,200,4,0.35,(0,30),-0.5)  # may be off; refine below
    print(n)
    for bw in (50,100,200,400):
        for order in (2,4):
            for win in (0.20,0.35):
                try:
                    s=one(f,v,tv,3000,bw,order,win,(0,30),s0[0]); e=one(f,v,tv,2000,bw,order,win,(Tf-90,Tf),s0[0])
                    print(f"   bw ±{bw:3d} order {order} win ±{win:.2f}: start E {s[0]:+.4f} W {s[1]:+.4f} | end E {e[0]:+.4f} W {e[1]:+.4f} | end-start E {1e3*(e[0]-s[0]):+6.1f} ms W {1e3*(e[1]-s[1]):+6.1f} ms")
                except Exception as ex: print("   fail",bw,order,win,ex)
