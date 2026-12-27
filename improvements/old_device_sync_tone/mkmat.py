import h5py,numpy as np,glob,os,subprocess,json
from scipy.signal import resample_poly
from lib import C
M=os.environ.get('OLDSYNC_MATS','mats')
# compact stand-in of the recorder file: channel 4 at 20 kHz (the two cached windows, zeros between) in the NI .mat layout
for h5 in sorted(glob.glob(f'{C}/*/*.h5')):
    sid=h5.split('/')[-2]; stem=os.path.basename(h5)[:-3]
    os.makedirs(f'{M}/{sid}',exist_ok=True); out=f'{M}/{sid}/{stem}.mat'
    if os.path.exists(out): continue
    with h5py.File(h5) as h:
        N=int(round(h.attrs['duration_s']*40000)); s=resample_poly(h['start'][3].astype(float),2,1); e=resample_poly(h['end'][3].astype(float),2,1); e0=int(round(h.attrs['end_t0']*40000))
    x=np.full(N,np.median(s)); x[:len(s)]=s; x[e0:e0+len(e)]=e[:N-e0]
    with h5py.File(out+'.tmp','w') as f:
        d=f.create_dataset('data',(4,N),'float64',chunks=(1,1<<16),compression='gzip',compression_opts=1,fillvalue=0.0)
        d[3]=x; f.create_dataset('fs',data=np.array([40000.0]))
    os.replace(out+'.tmp',out)
    r=subprocess.run(['ffprobe','-v','error','-show_entries','format=duration:stream=start_time,sample_rate','-of','json',h5[:-3]+'.mka'],capture_output=True,text=True)
    j=json.loads(r.stdout)
    json.dump(dict(mka=h5[:-3]+'.mka',duration=float(j['format']['duration']),start=float(j['streams'][0]['start_time']),rate=int(j['streams'][0]['sample_rate'])),open(f'{M}/{sid}/{stem}.json','w'))
