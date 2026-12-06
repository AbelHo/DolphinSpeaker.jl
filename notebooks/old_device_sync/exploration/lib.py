import subprocess, numpy as np, scipy.signal as ss, importlib.util, json
from pathlib import Path
spec=importlib.util.spec_from_file_location('avs','/home/spin/Documents/GitHub/DolphinSpeaker.jl/scripts/av_sync_offset_drift.py'); avs=importlib.util.module_from_spec(spec); spec.loader.exec_module(avs)
FF='ffmpeg'; FS=20000
def load_flac_ch4(path):
    r=subprocess.run([FF,'-v','error','-nostdin','-i',str(path),'-af','pan=mono|c0=c3','-f','s16le','-'],stdout=subprocess.PIPE)
    x=np.frombuffer(r.stdout,'<i2').astype(np.float32)/32768
    return ss.decimate(ss.decimate(x,5,ftype='fir',zero_phase=True),5,ftype='fir',zero_phase=True), len(x)
def load_video_audio(path):
    x,pts,ns=avs.decode_audio(FF,Path(path),1); 
    return x.astype(np.float32)/32768,pts,ns
def bp(x,fs,lo,hi,order=4):
    return ss.sosfiltfilt(ss.butter(order,[lo,hi],btype='band',fs=fs,output='sos'),x)
def env(y): return np.abs(ss.hilbert(y))
