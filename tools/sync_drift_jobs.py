#!/usr/bin/env python3
import csv, json, hashlib, sys, os
from pathlib import Path
out=Path(os.environ.get('SYNC_DRIFT_OUTPUT','calibration_runs/sync_drift_study'))
rows=list(csv.DictReader(open(out/'inventory.csv')))
jobs=[]
for row in rows:
    for take, files in json.loads(row.get('candidate_recorder_takes') or row['same_folder_recorder_takes']).items():
        name=row['recording_id']+'_'+take+'_'+hashlib.sha256(row['folder'].encode()).hexdigest()[:8]
        jobs.append(dict(id=name,folder=row['folder'],videos=json.loads(row['video_files']),recorders=files,duration_s=float(row['video_duration_s']),take=take,pairing_rule=row.get('pairing_rule','same_folder')))
(out/'jobs.json').write_text(json.dumps(jobs,indent=2))
if len(sys.argv)>1:
    jobs=[j for j in jobs if j['id'].startswith(sys.argv[1])]
    (out/'pilot_jobs.json').write_text(json.dumps(jobs,indent=2))
    print(json.dumps(jobs,indent=2))
else: print('jobs',len(jobs))
