#!/usr/bin/env python3
"""Inventory GoPro GPMF TMPC values in the first five seconds; source is read-only."""
import csv,datetime,json,os,statistics,subprocess,sys,traceback
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parent))
import gpmf_lens_info as g
import media_identity as m
O=Path(os.environ.get('SYNC_DRIFT_OUTPUT','calibration_runs/sync_drift_study'))
def log(op,e):
    try:
        with open(os.environ.get('SYNC_DRIFT_ERROR_LOG','docs/error.log'),'a') as f:f.write(f'\n{datetime.datetime.now(datetime.timezone.utc).isoformat()} pid={os.getpid()} sync_drift_temperature {op}: {type(e).__name__}: {e}\n{traceback.format_exc()}\n')
    except Exception as le:print('Cannot log error:',le,file=sys.stderr)
def main():
    inv=list(csv.DictReader(open(O/'inventory.csv')));cache=O/'temperature_proxy.csv';previous={}
    if cache.exists():previous={r['video_file']:r for r in csv.DictReader(cache.open())}
    out=[]
    for r in inv:
        path=json.loads(r['video_files'])[0]
        if path in previous:out.append(previous[path]);continue
        row={'folder':r['folder'],'recording_id':r['recording_id'],'video_file':path,'status':'unavailable'}
        try:
            pr=m.ffprobe(path,os.environ.get('FFPROBE')); idx=next((s['index'] for s in pr.get('streams',[]) if s.get('codec_tag_string')=='gpmd'),None)
            if idx is None:row['status']='no_gpmf_stream'
            else:
                ffmpeg=os.environ.get('FFMPEG','ffmpeg');data=b'';error=''
                for fmt in ('rawvideo','data'):
                    cmd=[ffmpeg,'-v','error','-t','5','-i',path,'-map',f'0:{idx}','-c','copy','-f',fmt,'pipe:1']
                    proc=subprocess.run(cmd,capture_output=True)
                    if proc.returncode==0 and proc.stdout:data=proc.stdout;break
                    error=proc.stderr.decode('utf8','replace')[:300]
                if not data:raise RuntimeError('GPMF head read failed: '+error)
                vals=g.parse_klv(data,{}).get('TMPC',[])
                nums=[float(x) for x in vals if isinstance(x,(int,float))]
                row.update(status='available' if nums else 'no_TMPC_in_head',
                           tempc_distinct_values=json.dumps(nums),tempc_distinct_count=len(nums),
                           tempc_median=statistics.median(nums) if nums else None,
                           tempc_min=min(nums) if nums else None,tempc_max=max(nums) if nums else None)
        except Exception as e:log('reading '+path,e);row['status']='error';row['error']=str(e)
        out.append(row)
    fields=['folder','recording_id','video_file','status','tempc_distinct_values','tempc_distinct_count','tempc_median','tempc_min','tempc_max','error']
    with cache.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(out)
    print(json.dumps({'files':len(out),'tempc_available':sum(r['status']=='available' for r in out)}))
if __name__=='__main__':main()
