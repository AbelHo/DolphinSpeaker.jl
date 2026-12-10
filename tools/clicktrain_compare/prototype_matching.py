# Prototype (2026-12-10, lead1) of the pairwise click matching in spec section 4.2; produced the pilot values.
# Superseded by compare_core.py once written.
import numpy as np, sys
P='/media/spin/anas2/data/calf/upload/results/tmp_20261007/Two-way_2males_06_10_2025/New_device_short/'
t=np.loadtxt(P+'combined_impulse__audacity.txt', usecols=0)
def load(folder):
    lab=[l.rstrip('\n').split('\t')[2] for l in open(P+folder+'/impulses_relabeled__audacity.txt')]
    idx=np.array([i for i,x in enumerate(lab) if x.startswith('train_')]); tr=np.array([lab[i].split()[0] for i in idx])
    o=np.lexsort((t[idx],tr)); idx,tr=idx[o],tr[o]; tt=t[idx]
    same_prev=np.r_[False,tr[1:]==tr[:-1]]; same_next=np.r_[tr[:-1]==tr[1:],False]
    gp=np.where(same_prev,np.r_[np.inf,np.diff(tt)],np.inf); gn=np.where(same_next,np.r_[np.diff(tt),np.inf],np.inf)
    ell=np.minimum(gp,gn)
    s=np.argsort(tt); return idx[s],tt[s],tr[s],ell[s]
def match(X,Y,tmax,alpha=0.5):
    ix,tx,_,lx=X; iy,ty,_,ly=Y
    cand=[]
    j0=0
    for i in range(len(tx)):
        while j0<len(ty) and ty[j0]<tx[i]-tmax: j0+=1
        j=j0
        while j<len(ty) and ty[j]<=tx[i]+tmax:
            tau=min(tmax,alpha*min(lx[i],ly[j])); d=abs(ty[j]-tx[i])
            if d<=tau: cand.append((d,i,j))
            j+=1
    cand.sort(); ux=set(); uy=set(); pairs=[]
    for d,i,j in cand:
        if i in ux or j in uy: continue
        ux.add(i); uy.add(j); pairs.append((i,j,ty[j]-tx[i]))
    return pairs
runs={'A':'manual_clicktrains_20261108','E':'manual_clicktrains_20261108_e','L':'manual_clicktrains_20261112_light'}
R={k:load(v) for k,v in runs.items()}
for a,b in [('A','E'),('A','L')]:
    for tmax in (0.001,0.003,0.006):
        p=match(R[a],R[b],tmax); n=len(p); P_=n/len(R[a][0]); R_=n/len(R[b][0])
        same=np.mean([R[a][0][i]==R[b][0][j] for i,j,_ in p]); dt=np.array([d for *_,d in p])*1e3
        print(f'{a} vs {b} tmax {tmax*1e3:.0f} ms: matched {n}, P {P_:.3f} R {R_:.3f} F1 {2*P_*R_/(P_+R_):.3f}, same detection {same:.3f}, |dt|>0.5ms {np.mean(abs(dt)>0.5):.3f}, |dt|>2ms {np.mean(abs(dt)>2):.3f}')
