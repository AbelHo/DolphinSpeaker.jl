import sys; sys.path.insert(0,'/tmp/claude-1000/s/794948768427/scratchpad/old')
from meas import *
D=Path("/media/spin/anas2/data/calf/upload/Two-way/Two-way_2males_06_10_2025/Old_device")
def flac_edges(path):
    r=subprocess.run([FF,'-v','error','-nostdin','-t','12','-i',str(path),'-af','pan=mono|c0=c3','-f','s16le','-'],stdout=subprocess.PIPE)
    x=np.frombuffer(r.stdout,'<i2').astype(np.float64)/32768; t=np.arange(len(x))/500000
    hi=x>0.5*x.max()*0.9 if False else x>0.1   # plateau ~0.195
    up=int(np.argmax(hi)); dn=up+int(np.argmax(~hi[up:]))
    # sub-sample crossing at 50% of plateau
    pl=np.median(x[up+1000:dn-1000]); 
    def cross(i,rising):
        lo,hi_=i-50,i+50; seg=x[lo:hi_]; thr=0.5*pl
        k=np.where((seg[:-1]<thr)&(seg[1:]>=thr))[0] if rising else np.where((seg[:-1]>=thr)&(seg[1:]<thr))[0]
        return t[lo+k[0]] if len(k) else t[i]
    return cross(up,True),cross(dn,False),float(pl)
def video_edges(v8,tv,t_up_exp,t_dn_exp,half=0.08):
    d=np.diff(v8); td=tv[1:]
    m=(td>t_up_exp-half)&(td<t_up_exp+half); i=np.where(m)[0]; up=td[i[int(np.argmax(d[i]))]]
    m=(td>t_dn_exp-half)&(td<t_dn_exp+half); i=np.where(m)[0]; dn=td[i[int(np.argmin(d[i]))]]; first=td[i[np.where(np.abs(d[i])>0.15)[0][0]]] if np.any(np.abs(d[i])>0.15) else dn
    return float(up),float(dn),float(first)
def run(name,end=True):
    r=measure(D/f"{name}.flac",D/f"{name}.mkv") if end else None
    return r
if __name__=='__main__':
    import json
    names=sys.argv[1:]
    res={}
    for n in names:
        f_up,f_dn,pl=flac_edges(D/f"{n}.flac")
        v8,pts,ns=load_video_audio(D/f"{n}.mkv"); tv=pts[0]+np.arange(len(v8))/8000
        r=measure(D/f"{n}.flac",D/f"{n}.mkv")
        exp=r['start']['off_E']
        vu,vd,vfirst=video_edges(v8,tv,f_up+exp-0.02,f_dn+exp-0.02,0.1)
        r['edge']=dict(f_up=f_up,f_dn=f_dn,plateau=pl,v_up=vu,v_dn=vd,v_dn_first=vfirst,off_up=vu-f_up,off_dn=vd-f_dn,off_dn_first=vfirst-f_dn)
        res[n]=r
        e=r['edge']; s=r['start']; en=r['end']
        print(f"{n}: START  edge-up {e['off_up']:+.4f}  edge-dn {e['off_dn']:+.4f} (first {e['off_dn_first']:+.4f}) | tone T50 {s['off_T50']:+.4f} E {s['off_E']:+.4f} W {s['off_W']:+.4f} | END  T50 {en['off_T50']:+.4f} E {en['off_E']:+.4f} W {en['off_W']:+.4f} | pulse width flac {f_dn-f_up:.4f} video {vd-vu:.4f}",flush=True)
    json.dump(res,open('/tmp/claude-1000/s/794948768427/scratchpad/old/res_all.json','w'),indent=1)
