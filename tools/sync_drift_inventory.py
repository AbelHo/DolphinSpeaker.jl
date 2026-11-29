#!/usr/bin/env python3
"""Read-only inventory of original uppercase GoPro chapter files and co-located F6 WAVs."""
import csv, json, os, re, subprocess, sys, traceback, datetime
from pathlib import Path
ROOT=Path(os.environ['SYNC_DRIFT_SOURCE']).expanduser().resolve()
OUT=Path(os.environ.get('SYNC_DRIFT_OUTPUT','calibration_runs/sync_drift_study'))
LOG=Path('docs/error.log')
def log(op, exc):
    try:
        with LOG.open('a') as f: f.write(f'\n{datetime.datetime.now(datetime.timezone.utc).isoformat()} pid={os.getpid()} sync_drift_inventory {op}: {type(exc).__name__}: {exc}\n{traceback.format_exc()}\n')
    except Exception as logerr: print('ERROR writing error log:',logerr,file=sys.stderr)
def probe(p):
    try:
        q=subprocess.run([os.environ.get('FFPROBE','ffprobe'),'-v','error','-show_streams','-show_format','-of','json',str(p)],capture_output=True,text=True,check=True,timeout=45)
        return json.loads(q.stdout)
    except Exception as e:
        log(f'probe {p}',e); return {'error':str(e)}
def main():
    groups={}
    for d, dirs, files in os.walk(ROOT):
        dirs[:]=[x for x in dirs if not (Path(d)==ROOT and x=='results') and x.lower() not in {'derived','combined','results'}]
        for name in files:
            m=re.fullmatch(r'(GH|GX)(\d{2})(\d{4})\.MP4',name)
            if m: groups.setdefault((d,m[1],m[3]),[]).append((int(m[2]),Path(d)/name))
    rows=[]
    for (d,prefix,num),files in sorted(groups.items()):
        files.sort(); v=[probe(p) for _,p in files]
        wavs=sorted(p for p in Path(d).iterdir() if p.is_file() and re.fullmatch(r'\d{6}_\d{3}(?:_\d{4})?\.WAV',p.name))
        takes={}
        for p in wavs:
            m=re.fullmatch(r'(\d{6}_\d{3})(?:_(\d{4}))?\.WAV',p.name)
            takes.setdefault(m[1],[]).append(str(p))
        durations=[]; fps=[]; a=[]; times=[]; errors=[]
        for obj in v:
            vs=next((s for s in obj.get('streams',[]) if s.get('codec_type')=='video'),{})
            au=next((s for s in obj.get('streams',[]) if s.get('codec_type')=='audio'),{})
            durations.append(float(vs.get('duration') or obj.get('format',{}).get('duration') or 0))
            fps.append(vs.get('avg_frame_rate',''));a.append(bool(au));times.append(obj.get('format',{}).get('tags',{}).get('creation_time',''));errors.append(obj.get('error',''))
        chap=[c for c,_ in files]
        rows.append({'folder':d,'recording_id':prefix+num,'chapters':json.dumps(chap),'video_files':json.dumps([str(p) for _,p in files]),'video_duration_s':round(sum(durations),6),'chapter_duration_s':json.dumps(durations),'fps':json.dumps(fps),'has_camera_audio':json.dumps(a),'camera_creation_time':json.dumps(times),'same_folder_recorder_takes':json.dumps(takes),'n_candidate_takes':len(takes),'chapter_missing_01':1 not in chap,'chapter_gaps':chap!=list(range(min(chap),max(chap)+1)),'probe_errors':json.dumps(errors)})
    OUT.mkdir(parents=True,exist_ok=True)
    with (OUT/'inventory.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]) if rows else ['folder','recording_id','chapters','video_files','video_duration_s','chapter_duration_s','fps','has_camera_audio','camera_creation_time','same_folder_recorder_takes','n_candidate_takes','chapter_missing_01','chapter_gaps','probe_errors']);w.writeheader();w.writerows(rows)
    eligible=[r for r in rows if r['n_candidate_takes']]
    print(json.dumps({'recordings':len(rows),'chapters':sum(len(json.loads(r['chapters'])) for r in rows),'hours':sum(r['video_duration_s'] for r in rows)/3600,'same_folder_recorder_candidates':len(eligible),'candidate_hours':sum(r['video_duration_s'] for r in eligible)/3600,'without_recorders':len(rows)-len(eligible),'multiple_takes':sum(r['n_candidate_takes']>1 for r in rows),'no_chapter_01':sum(r['chapter_missing_01'] for r in rows),'chapter_gaps':sum(r['chapter_gaps'] for r in rows)}))
if __name__=='__main__':main()
