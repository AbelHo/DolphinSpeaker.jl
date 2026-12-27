import pickle,glob,numpy as np,sys
from scipy.ndimage import maximum_filter1d
from pulse import pulse_curve
from lib import C
def grid(lags,z,g):
    return np.interp(g,lags,z,left=0,right=0)
g=np.arange(-30,30,0.0005)
def J(o,h5,shift=0.0,pc=None):
    lp,zp,_,_=pc
    zs=grid(*o['start']['tone_curve'],g); ze=grid(*o['end']['tone_curve'],g+shift); zp=grid(lp,zp,g)
    dt=o['end']['current']['t_rec']-o['start']['current']['t_rec']
    ze=maximum_filter1d(ze,int(2*150e-6*dt/0.0005)+1); zp=maximum_filter1d(zp,61); zs=maximum_filter1d(zs,21)
    return np.sqrt(zp**2+zs**2+ze**2)
if __name__=="__main__":
    for p in sorted(glob.glob('res/*.pkl')):
        o=pickle.load(open(p,'rb'))
        if o['sid'] not in sys.argv[1:] or 'tone_curve' not in o.get('end',{}): continue
        h5=f"{C}/{o['sid']}/{o['stem']}.h5"; pc=pulse_curve(h5)
        out=[]
        for lo,hi in ((-30,30),(-2,1)):
            j=J(o,h5,0,pc); m=(g>=lo)&(g<=hi); k=np.flatnonzero(m)[np.argmax(j[m])]
            far=m&(np.abs(g-g[k])>0.3); r=j[k]/j[far].max()
            # null: same search with the end burst shifted by an implausible drift (1-10 s)
            null=[J(o,h5,s,pc)[m].max() for s in (-10,-7,-4,-2,-1,1,2,4,7,10)]
            out.append(f"[{lo},{hi}] lag {g[k]:+.3f} J {j[k]:.1f} ratio {r:.2f} null max {max(null):.1f} med {np.median(null):.1f}")
        print(o['sid'],o['stem'][9:17],' | '.join(out),flush=True)
