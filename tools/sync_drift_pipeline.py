#!/usr/bin/env python3
"""Reproducible folder-level GoPro / recorder clock-drift study.

Import `run_sync_drift_study` or run `python tools/sync_drift_pipeline.py --help`.
The source folder is only read. Files and append-only failure logs are written
under output_dir.
"""
from __future__ import annotations
import argparse, csv, datetime, hashlib, importlib.metadata, json, os, subprocess, sys, tempfile, traceback, zipfile
from pathlib import Path

REPO=Path(__file__).resolve().parent.parent
DEFAULT_SETTINGS={'window_s':6.0,'spacing_s':25.0,'dense_band_high_hz':10000.0,
                  'min_score':0.08,'min_ambiguity':1.15,'residual_limit_s':0.015,
                  'recorder_channel':1,'allow_sibling_pairs':False}

def _log(op,exc,path=None):
    try:
        with Path(path or os.environ.get('SYNC_DRIFT_ERROR_LOG',REPO/'docs/error.log')).open('a') as f:
            f.write(f'\n{datetime.datetime.now(datetime.timezone.utc).isoformat()} pid={os.getpid()} sync_drift_pipeline {op}: {type(exc).__name__}: {exc}\n{traceback.format_exc()}\n')
    except Exception as logerr:
        print(f'Failed to append error log: {logerr}',file=sys.stderr)

def generate_sync_drift_report(output_dir, *, report_path=None, plots=True, analyses=None):
    """Regenerate figures and reports from saved CSVs, without accessing source media.

    The original measurement code in code_snapshot.zip is preserved even when
    current synchronization sources differ. A custom report_path controls both
    the Markdown location and its same-stem standalone HTML companion.
    """
    out=Path(output_dir).expanduser().resolve()
    if not (out/'recordings.csv').is_file() or not (out/'anchors.csv').is_file():
        raise ValueError('Saved recordings.csv and anchors.csv are required')
    cfg_path=out/'analysis_settings.json'
    cfg=json.loads(cfg_path.read_text()) if cfg_path.exists() else {}
    analyses=list(cfg.get('analyses',['curvature','prediction','boundaries','temperature']) if analyses is None else analyses)
    if set(analyses)-{'curvature','prediction','boundaries','temperature'}:raise ValueError('Unknown analysis')
    target=(Path(report_path).expanduser().resolve() if report_path is not None else out/'report.md')
    if target.suffix.lower()!='.md':raise ValueError('report_path must end in .md')
    target.parent.mkdir(parents=True,exist_ok=True)
    cfg_path.write_text(json.dumps({'analyses':analyses,'plots':bool(plots)},indent=2)+'\n')
    env=os.environ.copy();env.update(SYNC_DRIFT_OUTPUT=str(out),SYNC_DRIFT_REPORT=str(target),
        SYNC_DRIFT_ANALYSES=json.dumps(analyses),SYNC_DRIFT_PLOTS='1' if plots else '0',SYNC_DRIFT_ERROR_LOG=str(out/'error.log'))
    env.setdefault('MPLCONFIGDIR',str(Path(tempfile.gettempdir())/'sync_drift_mpl'))
    def run(cmd):
        try:subprocess.run(cmd,cwd=REPO,env=env,check=True)
        except Exception as e:_log('report generation '+str(cmd[0]),e,out/'error.log');raise
    if plots:run([sys.executable,'-I','tools/sync_drift_plots.py'])
    run([sys.executable,'-I','tools/sync_drift_report.py'])
    archive=out/'code_snapshot.zip';manifest_path=out/'manifest.json'
    if archive.exists() and manifest_path.exists():
        manifest=json.loads(manifest_path.read_text())
        with zipfile.ZipFile(archive) as z:items={name:z.read(name) for name in z.namelist()}
        for name,expected in manifest.get('measurement_code_sha256',{}).items():
            if name not in items or hashlib.sha256(items[name]).hexdigest()!=expected:
                raise ValueError('Saved measurement code snapshot does not match its manifest: '+name)
        for name in ('tools/sync_drift_pipeline.py','tools/sync_drift_plots.py','tools/sync_drift_report.py','docs/sync_drift_study.md'):
            if name in manifest.get('measurement_code_sha256',{}):raise ValueError('Refusing to replace recorded measurement code: '+name)
            items[name]=(REPO/name).read_bytes()
        tmp=archive.with_name(archive.name+'.tmp')
        with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED) as z:
            for name,data in sorted(items.items()):
                entry=zipfile.ZipInfo(name,(1980,1,1,0,0,0));entry.compress_type=zipfile.ZIP_DEFLATED;z.writestr(entry,data)
        tmp.replace(archive)
    return {'report':str(target),'report_html':str(target.with_suffix('.html')) if target.with_suffix('.html').exists() else None,
            'output_dir':str(out),'plots':bool(plots),'analyses':analyses}

def run_sync_drift_study(folder, output_dir=None, *, settings=None, allow_sibling_pairs=None, inventory_only=False,
                         synchronize=True, analyze=True, report=True, analyses=None, plots=True, recording_ids=None, sensitivity_ids=None,
                         julia_executable='julia', python_executable=None, threads='auto', hash_media=None, verify_media=False,
                         ffmpeg=None, ffprobe=None):
    """Study all original uppercase GoPro chapters in folder and descendants.

    Parameters: `settings` may override keys in DEFAULT_SETTINGS. `recording_ids`
    is an optional sequence of exact job IDs or camera recording IDs; omit to
    process all. `inventory_only` disables audio decoding. `synchronize=False`
    recomputes analysis from existing checkpoints. One JSON checkpoint is written
    per candidate take, and a manifest prevents mixing different fit settings.
    `allow_sibling_pairs` opts in to a direct GoPro/Recorder sibling layout.
    Returns paths and counts. Raise on a failed subprocess; per-recording failures
    are instead checkpointed and exposed as failures in the analysis.
    """
    if hash_media is None: hash_media=False
    if verify_media: hash_media=True
    source=Path(folder).expanduser().resolve()
    if output_dir is None:
        output_dir=REPO/'calibration_runs'/'sync_drift_study'/'reproducible'/hashlib.sha256(str(source).encode()).hexdigest()[:12]
    out=Path(output_dir).expanduser().resolve()
    if not source.is_dir(): raise ValueError(f'Input folder does not exist: {source}')
    if out==source or (out.is_relative_to(source) and not out.is_relative_to(source/'results')):
        raise ValueError('Output must be outside the source folder, or inside its results/ subtree')
    cfg={**DEFAULT_SETTINGS,**(settings or {})}
    if allow_sibling_pairs is not None:
        if settings and 'allow_sibling_pairs' in settings and settings['allow_sibling_pairs']!=allow_sibling_pairs:raise ValueError('Conflicting allow_sibling_pairs settings')
        cfg['allow_sibling_pairs']=allow_sibling_pairs
    unknown=set(cfg)-set(DEFAULT_SETTINGS)
    if unknown:raise ValueError(f'Unknown settings: {sorted(unknown)}')
    for key in ('window_s','spacing_s','dense_band_high_hz','min_score','min_ambiguity','residual_limit_s'):
        cfg[key]=float(cfg[key])
    cfg['recorder_channel']=int(cfg['recorder_channel'])
    if not isinstance(cfg['allow_sibling_pairs'],bool):raise ValueError('allow_sibling_pairs must be a boolean')
    if not (cfg['window_s']>0 and cfg['spacing_s']>0 and 200<cfg['dense_band_high_hz']<24000 and
            0<=cfg['min_score']<=1 and cfg['min_ambiguity']>=1 and cfg['residual_limit_s']>0 and cfg['recorder_channel']>=1):
        raise ValueError('Invalid window, spacing, band, quality threshold, residual limit, or channel')
    out.mkdir(parents=True,exist_ok=True)
    code_files=sorted((REPO/'src'/'clicker_calibration').glob('*.jl'))+[REPO/'tools'/'sync_drift_study.jl',REPO/'tools'/'sync_drift_inventory.py',REPO/'tools'/'sync_drift_jobs.py',REPO/'Project.toml']
    if (REPO/'Manifest.toml').exists():code_files.append(REPO/'Manifest.toml')
    code_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in code_files}
    manifest={'schema':'sync-drift-study/1','source':str(source),'settings':cfg,'measurement_code_sha256':code_hashes}
    manifest_path=out/'manifest.json'
    if manifest_path.exists():
        previous=json.loads(manifest_path.read_text())
        if previous!=manifest: raise ValueError('Existing output manifest has a different source or fit settings; use a new output directory')
    elif any(out.iterdir()):
        raise ValueError('Output directory is nonempty and has no study manifest; use a new or empty directory')
    else:manifest_path.write_text(json.dumps(manifest,indent=2)+'\n')
    config_path=out/'settings.json'; config_path.write_text(json.dumps(cfg,indent=2)+'\n')
    snapshot_files=code_files + [REPO/'tools'/x for x in ('sync_drift_pipeline.py','sync_drift_inventory.py','sync_drift_jobs.py','sync_drift_temperature.py','sync_drift_analyze.py','sync_drift_plots.py','sync_drift_report.py','sync_drift_compare.py','test_sync_drift_pairing.py','sync_drift_sensitivity.jl','sync_drift_run_20261130.jl','gpmf_lens_info.py','media_identity.py')]
    snapshot_files.append(REPO/'docs'/'sync_drift_study.md')
    with zipfile.ZipFile(out/'code_snapshot.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(set(snapshot_files)):
            entry=zipfile.ZipInfo(str(p.relative_to(REPO)),(1980,1,1,0,0,0));entry.compress_type=zipfile.ZIP_DEFLATED
            z.writestr(entry,p.read_bytes())
    analyses=['curvature','prediction','boundaries','temperature'] if analyses is None else list(analyses)
    if set(analyses)-{'curvature','prediction','boundaries','temperature'}: raise ValueError('Unknown analysis')
    analysis_cfg={'analyses':analyses,'plots':bool(plots)}
    (out/'analysis_settings.json').write_text(json.dumps(analysis_cfg,indent=2)+'\n')
    env=os.environ.copy();env.update(SYNC_DRIFT_SOURCE=str(source),SYNC_DRIFT_OUTPUT=str(out),SYNC_DRIFT_REPORT=str(out/'report.md'),SYNC_DRIFT_ANALYSES=json.dumps(analyses),SYNC_DRIFT_PLOTS='1' if plots else '0',SYNC_DRIFT_ALLOW_SIBLING_PAIRS='1' if cfg['allow_sibling_pairs'] else '0',SYNC_DRIFT_ERROR_LOG=str(out/'error.log'),CLICKER_ERROR_LOG=str(out/'error.log'))
    if ffmpeg:env['FFMPEG']=str(ffmpeg)
    if ffprobe:env['FFPROBE']=str(ffprobe)
    env.setdefault('MPLCONFIGDIR',str(out/'matplotlib_cache'))
    py=python_executable or sys.executable
    def run(cmd):
        try:subprocess.run(cmd,cwd=REPO,env=env,check=True)
        except Exception as e:_log('subprocess '+str(cmd[0]),e,out/'error.log');raise
    run([py,'-I','tools/sync_drift_inventory.py'])
    run([py,'-I','tools/sync_drift_jobs.py'])
    jobs=json.loads((out/'jobs.json').read_text())
    inventory=list(csv.DictReader((out/'inventory.csv').open()))
    input_paths=sorted({p for row in inventory for p in json.loads(row['video_files'])} |
                       {p for j in jobs for p in j['recorders']})
    snapshot={p:{'size_bytes':Path(p).stat().st_size,'mtime_ns':Path(p).stat().st_mtime_ns} for p in input_paths}
    snapshot_path=out/'input_snapshot.json'
    previous_snapshot=json.loads(snapshot_path.read_text()) if snapshot_path.exists() else {}
    previous_base={p:{k:v for k,v in q.items() if k in ('size_bytes','mtime_ns')} for p,q in previous_snapshot.items()}
    if previous_snapshot and previous_base!=snapshot:
        raise ValueError('Input file names, sizes, or modification times changed since the last run; use a new output directory')
    for path,info in snapshot.items():
        if previous_snapshot.get(path,{}).get('sha256'):
            info['sha256']=previous_snapshot[path]['sha256']
    def save_snapshot():
        tmp=snapshot_path.with_name(snapshot_path.name+'.tmp')
        tmp.write_text(json.dumps(snapshot,indent=2)+'\n');tmp.replace(snapshot_path)
    save_snapshot()
    missing=sum(1 for q in snapshot.values() if not q.get('sha256'))
    if hash_media: print(f'Hashing {len(snapshot) if verify_media else missing} media files; checkpoints are saved after each file.',flush=True)
    completed=0
    for path,info in snapshot.items():
        if not hash_media or (info.get('sha256') and not verify_media):continue
        digest=hashlib.sha256()
        try:
            with open(path,'rb') as f:
                for chunk in iter(lambda:f.read(1024*1024),b''):digest.update(chunk)
            now=Path(path).stat()
            if now.st_size!=info['size_bytes'] or now.st_mtime_ns!=info['mtime_ns']:
                raise ValueError('Input changed while hashing: '+path)
        except Exception as e:_log('hash media '+path,e,out/'error.log');raise
        if 'sha256' in info and info['sha256']!=digest.hexdigest():raise ValueError('Media hash changed: '+path)
        info['sha256']=digest.hexdigest();completed+=1;save_snapshot()
        print(f'Hashed {completed}/{len(snapshot) if verify_media else missing}: {path}',flush=True)
    versions={'python':sys.version,'project_sha256':hashlib.sha256((REPO/'Project.toml').read_bytes()).hexdigest(),
              'manifest_sha256':hashlib.sha256((REPO/'Manifest.toml').read_bytes()).hexdigest() if (REPO/'Manifest.toml').exists() else None}
    for package in ('numpy','scipy','matplotlib'):
        try:versions[package]=importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:versions[package]='unavailable'
    for name,exe in [('ffmpeg',ffmpeg or env.get('FFMPEG','ffmpeg')),('ffprobe',ffprobe or env.get('FFPROBE','ffprobe'))]:
        try:
            v=subprocess.run([str(exe),'-version'],capture_output=True,text=True,check=True,timeout=10)
            versions[name]=v.stdout.splitlines()[0]
        except Exception as e:
            _log('version '+name,e,out/'error.log');versions[name]='unavailable: '+str(e)
    if not inventory_only and synchronize and jobs:
        try:
            v=subprocess.run([str(julia_executable),'--version'],capture_output=True,text=True,check=True,timeout=20)
            versions['julia']=v.stdout.strip()
        except Exception as e:_log('Julia version probe',e,out/'error.log');raise
    runtime_path=out/'runtime_versions.json'
    if runtime_path.exists():
        old=json.loads(runtime_path.read_text())
        changed=[k for k in ('ffmpeg','ffprobe','julia') if k in old and k in versions and old[k]!=versions[k]]
        if changed:raise ValueError('Media or Julia tool versions changed: '+', '.join(changed)+'; use a new output directory')
        versions={**old,**versions}
    runtime_path.write_text(json.dumps(versions,indent=2)+'\n')
    chosen=jobs if recording_ids is None else [j for j in jobs if j['id'] in recording_ids or j['id'].split('_')[0] in recording_ids]
    if recording_ids is not None:
        unmatched=[x for x in recording_ids if not any(j['id']==x or j['id'].split('_')[0]==x for j in jobs)]
        if unmatched:raise ValueError(f'No candidate take matched recording IDs: {unmatched}')
    selection=out/'selected_jobs.json';selection.write_text(json.dumps(chosen,indent=2)+'\n')
    if not inventory_only and synchronize and chosen:
        run([str(julia_executable),'--project=.','--startup-file=no',f'--threads={threads}',
             'tools/sync_drift_study.jl',str(selection),str(out/'recordings'),str(config_path)])
    if not inventory_only and sensitivity_ids:
        paths=[str(out/'recordings'/(j['id']+'.json')) for j in jobs if ('all' in sensitivity_ids or j['id'] in sensitivity_ids or j['id'].split('_')[0] in sensitivity_ids) and (out/'recordings'/(j['id']+'.json')).exists()]
        if paths:run([str(julia_executable),'--project=.','--startup-file=no',f'--threads={threads}',
                      'tools/sync_drift_sensitivity.jl',str(out/'sensitivity'),*paths])
    if not inventory_only and analyze and inventory:
        if 'temperature' in analyses:run([py,'-I','tools/sync_drift_temperature.py'])
        run([py,'-I','tools/sync_drift_analyze.py'])
        if plots:run([py,'-I','tools/sync_drift_plots.py'])
        if report:run([py,'-I','tools/sync_drift_report.py'])
    count=sum(1 for _ in csv.DictReader((out/'inventory.csv').open()))
    return {'source':str(source),'output_dir':str(out),'recordings_in_inventory':count,
            'candidate_takes':len(jobs),'selected_candidate_takes':len(chosen),
            'inventory_csv':str(out/'inventory.csv'),'manifest':str(manifest_path),
            'recordings_csv':str(out/'recordings.csv') if (out/'recordings.csv').exists() else None,
            'report':str(out/'report.md') if (out/'report.md').exists() else None,
            'report_html':str(out/'report.html') if (out/'report.html').exists() else None}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder',nargs='?',help='run or a legacy source folder');ap.add_argument('--output-dir','--out',dest='output_dir')
    ap.add_argument('--source',help='Source folder; otherwise SYNC_DRIFT_SOURCE or the original study manifest')
    ap.add_argument('--allow-sibling-pairs',action='store_true',help='Allow GoPro/ recordings to pair with a sibling Recorder/ folder')
    ap.add_argument('--report-only',action='store_true',help='Regenerate charts and report from saved CSVs without source media')
    ap.add_argument('--report-path',help='Markdown destination for --report-only; HTML uses the same stem')
    ap.add_argument('--inventory-only',action='store_true');ap.add_argument('--no-sync',action='store_true')
    ap.add_argument('--no-analysis',action='store_true');ap.add_argument('--no-report',action='store_true')
    ap.add_argument('--recording',action='append',help='Exact camera recording ID or candidate job ID; repeatable')
    ap.add_argument('--analysis',action='append',choices=['curvature','prediction','boundaries','temperature'],help='Select optional analyses; repeatable, default all')
    ap.add_argument('--no-plots',action='store_true')
    ap.add_argument('--hash-media',action=argparse.BooleanOptionalAction,default=None,help='Optionally record full-file SHA-256 (default off)')
    ap.add_argument('--verify-media',action='store_true',help='Re-read and verify previously hashed media')
    ap.add_argument('--sensitivity',action='append',help='Run optional band/window sensitivity for this camera ID, job ID, or all')
    ap.add_argument('--window-s',type=float,default=6.0);ap.add_argument('--spacing-s',type=float,default=25.0)
    ap.add_argument('--band-high-hz',type=float,default=10000.0);ap.add_argument('--min-score',type=float,default=.08)
    ap.add_argument('--min-ambiguity',type=float,default=1.15);ap.add_argument('--residual-limit-s',type=float,default=.015)
    ap.add_argument('--recorder-channel',type=int,default=1);ap.add_argument('--threads',default='auto')
    ap.add_argument('--julia-executable',default='julia');ap.add_argument('--ffmpeg');ap.add_argument('--ffprobe')
    args=ap.parse_args()
    if args.report_only:
        if not args.output_dir:ap.error('--report-only requires --output-dir')
        print(json.dumps(generate_sync_drift_report(args.output_dir,report_path=args.report_path,plots=not args.no_plots,analyses=args.analysis),indent=2));return
    if args.folder=='run':
        default_manifest=REPO/'calibration_runs'/'sync_drift_study'/'manifest.json'
        original_source=json.loads(default_manifest.read_text()).get('source') if default_manifest.exists() else None
        source=args.source or os.environ.get('SYNC_DRIFT_SOURCE') or original_source
    else:source=args.source or args.folder or os.environ.get('SYNC_DRIFT_SOURCE')
    if not source:ap.error('provide --source, SYNC_DRIFT_SOURCE, or a legacy folder argument')
    if args.report_path:ap.error('--report-path requires --report-only')
    settings={'window_s':args.window_s,'spacing_s':args.spacing_s,'dense_band_high_hz':args.band_high_hz,
        'min_score':args.min_score,'min_ambiguity':args.min_ambiguity,'residual_limit_s':args.residual_limit_s,'recorder_channel':args.recorder_channel,'allow_sibling_pairs':args.allow_sibling_pairs}
    result=run_sync_drift_study(source,args.output_dir,settings=settings,inventory_only=args.inventory_only,
        synchronize=not args.no_sync,analyze=not args.no_analysis,report=not args.no_report,analyses=args.analysis,plots=not args.no_plots,recording_ids=args.recording,sensitivity_ids=args.sensitivity,
        julia_executable=args.julia_executable,threads=args.threads,hash_media=args.hash_media,verify_media=args.verify_media,ffmpeg=args.ffmpeg,ffprobe=args.ffprobe)
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
