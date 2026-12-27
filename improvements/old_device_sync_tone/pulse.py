from det import *
# The recorder's sync signal: a 100 ms DC pulse that starts 0.225 s before the centre of the 0.25 s start burst.
PULSE_LEAD, PULSE_W = 0.225, 0.100
SOS=ss.butter(3,[20,1500],'bandpass',fs=8000,output='sos')
def ideal_pulse():
    x=np.zeros(int(0.9*8000)); x[3200:3200+int(PULSE_W*8000)]=1.0       # onset at sample 3200
    return ss.sosfiltfilt(SOS,x)[3200-160:3200+int(PULSE_W*8000)+160]
def pulse_curve(h5):
    with h5py.File(h5) as h: r=clean_rec(h['start'][3].astype(float))
    x,t,_=camaudio(h5[:-3]+'.mka'); y,_=dehum(x)
    b=find_burst(r[:30*FS],0.0,3000)
    tr=b['t0']-PULSE_LEAD
    lags,z=score_lags(ss.sosfiltfilt(SOS,y),t,(ideal_pulse(),160,tr),None,30.0)
    return lags,z,tr,PULSE_W
if __name__=="__main__":
    for h5 in sorted(glob.glob(f'{C}/*/*.h5')):
        sid=h5.split('/')[-2]
        if sys.argv[1:] and sid not in sys.argv[1:]: continue
        lags,z,tr,w=pulse_curve(h5); b=best(lags,z)
        # where the recorder's own pulse really starts (to check PULSE_LEAD)
        with h5py.File(h5) as h: r=clean_rec(h['start'][3].astype(float))
        i=int(round(tr*FS)); seg=r[i-1000:i+1000]; d=np.diff(np.convolve(seg,np.ones(20)/20,'same'))[20:-20]
        print(sid,os.path.basename(h5)[9:17],f"lag {b['lag']:+.3f} z {b['z']:.1f} ratio {b['ratio']:.2f} | rec edge at {1000*(np.argmax(d)+20-1000)/FS:+.1f} ms from assumed, step {d.max()*20:.2f} V",flush=True)
