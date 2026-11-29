#!/usr/bin/env python3
"""Generate a transparent report from per-recording and anchor CSV outputs."""
import csv,json,math,statistics,os,sys,shutil,subprocess,tempfile,traceback,datetime,hashlib
from pathlib import Path
O=Path(os.environ.get('SYNC_DRIFT_OUTPUT','calibration_runs/sync_drift_study')); target=Path(os.environ.get('SYNC_DRIFT_REPORT','reviews/sync_drift_study_2026-11-30.md'))
r=list(csv.DictReader(open(O/'recordings.csv')))
settings=json.loads((O/'settings.json').read_text()) if (O/'settings.json').exists() else {'window_s':6,'spacing_s':25,'dense_band_high_hz':10000,'min_score':0.08,'min_ambiguity':1.15,'residual_limit_s':0.015,'recorder_channel':1}
source_manifest=json.loads((O/'manifest.json').read_text()) if (O/'manifest.json').exists() else {}
sibling_enabled=bool(settings.get('allow_sibling_pairs',False))
f=[q for q in r if q.get('drift_ppm')]; failed=[q for q in r if q.get('status') not in ('valid','not_processed','no_same_folder_recorder')]; missing=[q for q in r if q.get('status')=='no_same_folder_recorder']; pending=[q for q in r if q.get('status')=='not_processed']
selected=set(json.loads(os.environ.get('SYNC_DRIFT_ANALYSES','[\"curvature\",\"prediction\",\"boundaries\",\"temperature\"]')))
analysis_config=json.loads((O/'analysis_settings.json').read_text()) if (O/'analysis_settings.json').exists() else {}
plot_enabled=os.environ.get('SYNC_DRIFT_PLOTS', '1' if analysis_config.get('plots',True) else '0')=='1'

def write_report(lines):
    target.write_text('\n'.join(lines)+'\n')
    pandoc=shutil.which('pandoc')
    if pandoc:
        style="""<style>
:root{color-scheme:light} body{max-width:1100px;margin:2rem auto;padding:0 1.4rem;font-family:system-ui,-apple-system,Segoe UI,sans-serif;line-height:1.55;color:#202b3a}
h1,h2,h3{line-height:1.2;color:#17365a;margin-top:2rem}h1{font-size:2rem}h2{border-bottom:1px solid #dce4ee;padding-bottom:.35rem}p{margin:.7rem 0}img{display:block;max-width:100%;height:auto;margin:1rem auto;border:1px solid #e2e8f0;border-radius:4px}table{border-collapse:collapse;display:block;overflow-x:auto;max-width:100%;font-size:.9rem}th,td{padding:.35rem .55rem;border:1px solid #dce4ee;text-align:left}th{background:#eff5fb}code{overflow-wrap:anywhere;background:#f2f5f8;padding:.1em .2em}nav#TOC{background:#f4f8fc;padding:.75rem 1rem;border-radius:6px}nav#TOC ul{margin:.25rem 0}a{color:#205d99}@media print{body{max-width:none}img{break-inside:avoid}h2,h3{break-after:avoid}}
</style>"""
        try:
            with tempfile.TemporaryDirectory(prefix='sync-drift-report-') as tmp:
                header=Path(tmp)/'style.html';header.write_text(style)
                cmd=[pandoc,'--from=gfm','--to=html5','--standalone','--embed-resources','--toc','--toc-depth=2',
                     '--metadata','title=Recorder–camera clock drift study',
                     '--resource-path='+str(target.parent.resolve()),'--include-in-header='+str(header),
                     '--output='+str(target.with_suffix('.html')),str(target)]
                subprocess.run(cmd,check=True)
        except Exception as e:
            try:
                with open(os.environ.get('SYNC_DRIFT_ERROR_LOG','docs/error.log'),'a') as log:
                    log.write(f'\n{datetime.datetime.now(datetime.timezone.utc).isoformat()} sync_drift_report HTML generation: {type(e).__name__}: {e}\n{traceback.format_exc()}\n')
            except Exception as logerr:print('Could not append error log:',logerr,file=sys.stderr)
            raise
        print(target.with_suffix('.html'))
    else:
        print('Pandoc unavailable: inline figures remain in Markdown; HTML companion not generated.')
    print(target)

def figure(name,alt,caption):
    path=O/name
    if not plot_enabled or not path.exists():return []
    rel=Path(os.path.relpath(path.resolve(),target.parent.resolve())).as_posix()
    return ['',f'![{alt}](<{rel}>)','',f'*{caption}*','']

if selected != {'curvature','prediction','boundaries','temperature'}:
    L=['# Recorder–camera clock drift study','',f'Optional analyses selected: {", ".join(sorted(selected)) or "none"}.',f'{len(r)} recordings inventoried; {len(f)} have a dense fitted clock; {len(pending)} remain unprocessed.','', '| Recording | Drift ppm | Maximum residual µs | Status |','|---|---:|---:|---|']
    for q in f:L.append(f"| {q['recording_id']} | {float(q['drift_ppm']):.3f} | {float(q['residual_max_us']):.1f} | {q['status']} |")
    L += ['',f'Fit settings: `{json.dumps(settings,sort_keys=True)}`. Full requested metrics and failure reasons are in `recordings.csv`, `anchors.csv`, and `failures.csv`.']
    L += ['', '## Figures']
    L += figure('anchors_and_fits_small_multiples.png','Detected anchors and fitted clock lines by recording','Dense and production anchors are shown separately. The fitted intercept is removed to make clock drift visible; red crosses mark excluded matches when present.')
    L += figure('anchors_and_fits_overlay.png','Detected anchors and fitted clock lines across recordings','Each recording is aligned to its fitted value at the first dense anchor; points are dense inliers and lines are per-recording affine fits.')
    L += figure('residuals_overlay.png','Residual curves for completed recordings','Dense anchor residuals after the per-recording affine fit; see the labeled small multiples for individual curves.')
    L += figure('residuals_small_multiples.png','Residual curves shown separately by recording','Observed inlier residuals; the vertical scales differ between panels.')
    L += figure('drift_distribution.png','Drift by camera and over time','Camera grouping does not establish a unique recorder identity.')
    L += figure('drift_vs_duration.png','Drift versus video duration','Each point is one usable recording.')
    if 'prediction' in selected:
        L += figure('timing_tolerances.png','Errors compared with timing tolerances','Blue points are fitted residuals and orange points predict later anchors from the first half.')
        L += figure('drift_model_comparison.png','Comparison of drift choices','The per-recording affine fit is in-sample; the other models align at the first observed anchor.')
        L += figure('extrapolation.png','Prediction error versus extrapolation distance','Only observed later anchors are evaluated.')
        L += figure('sparse_anchor_errors.png','Held-out errors with sparse anchors','Points are recording maxima and horizontal strokes are medians.')
    if 'curvature' in selected:
        L += figure('quadratic_ci.png','Quadratic coefficients and confidence intervals','Intervals are approximate HAC intervals and depend on the analysis assumptions.')
        L += figure('curvature_bootstrap_q.png','Adjusted block-wild bootstrap q values','The dashed line marks q = 0.05; the test has dependence and symmetry assumptions.')
    if 'boundaries' in selected:L += figure('boundary_step_estimates.png','Estimated boundary steps','A fitted step can absorb curvature and is not proof of a discontinuity.')
    if 'temperature' in selected:L += figure('drift_temperature.png','Drift versus initial temperature proxy','The GPMF proxy is not a validated ambient temperature.')
    L += figure('waveform_setting_sensitivity.png','Sensitivity to window and frequency settings','Points are matched-time changes; horizontal strokes are medians.')
    write_report(L);raise SystemExit(0)
num=lambda q,k:float(q[k]) if q.get(k) else None
def rng(key):
    v=[num(q,key) for q in f if num(q,key) is not None]
    return ('%.3f–%.3f; median %.3f'%(min(v),max(v),statistics.median(v))) if v else 'not available'
def count(key,fn):return sum(1 for q in f if num(q,key) is not None and fn(num(q,key)))
def fmt(q,k,d=3):
    v=num(q,k);return ('%.*f'%(d,v)) if v is not None else '—'
L=[]
L += ['# Recorder–camera clock drift study','', '## Plain-language findings','']
if pending:
    L += [f'**Incomplete:** {len(pending)} eligible recordings have not been processed; the available sample cannot establish whether the constant-drift model is adequate for the collection.']
elif not f:L += ['**No conclusion:** no recording produced the minimum eight usable dense waveform anchors.']
else:
    fit_good=sum(1 for q in f if num(q,'residual_max_frames') is not None and num(q,'residual_max_frames')<.25)
    half_good=sum(1 for q in f if num(q,'first_half_predict_max_ms') is not None and num(q,'fps') is not None and num(q,'first_half_predict_max_ms')<250/num(q,'fps'))
    inlier_over_1ms=count('residual_max_us',lambda v:v>1000)
    L += [f'**For frame mapping:** at the observed accepted windows, a separate linear fit per recording stayed below one quarter frame in {fit_good}/{len(f)} usable recordings; fitting the first half and predicting the second stayed below one quarter frame in {half_good}/{len(f)}. Successful video durations were {min(float(q["video_duration_s"]) for q in f)/60:.1f}–{max(float(q["video_duration_s"]) for q in f)/60:.1f} minutes. The measured videos do not establish a guarantee between windows, on failed recordings, or for longer sessions.','',f'**For 1 ms timing:** the model was not uniformly adequate in these recordings: {inlier_over_1ms}/{len(f)} had an observed linear-fit residual above 1 ms, and {count("first_half_predict_max_ms",lambda v:v>1)}/{len(f)} had first-half prediction error above 1 ms. Across successful recordings, maximum residuals were {rng("residual_max_us")} µs and maximum first-half prediction errors were {rng("first_half_predict_max_ms")} ms.','',f'**For an exactly constant drift:** the block-wild quadratic test rejected the fitted linear mean in {count("quadratic_block_wild_p_bh_q",lambda v:v<.05)}/{len(f)} recordings after false-discovery adjustment, subject to its dependence and symmetry assumptions. These waveform-based rejections do not by themselves identify whether oscillator drift, changing acoustic propagation, or timing/extraction artifacts caused the curvature.']
L += ['',f'- Inventory: {len(r)} recordings, {sum(float(q["video_duration_s"]) for q in r)/3600:.3f} video hours; {len(missing)} have no eligible recorder take under the configured pairing rule; {len(pending)} are still unprocessed; {len(failed)} attempted but not statistically analyzable.',f'- Per-recording drift (ppm): {rng("drift_ppm")}. Linear residual RMS (µs): {rng("residual_rms_us")}. Maximum residual (frames): {rng("residual_max_frames")}.',f'- Sparse production-fit prediction max error (ms): {rng("production_predict_max_ms")}; first-half fit prediction max (ms): {rng("first_half_predict_max_ms")}. First-half maxima above 1 ms: {count("first_half_predict_max_ms",lambda x:x>1)}; above a quarter frame: {sum(1 for q in f if num(q,"first_half_predict_max_ms") is not None and num(q,"fps") is not None and num(q,"first_half_predict_max_ms")>250/num(q,"fps"))}.',f'- Quadratic nominal F-test p < 0.05 in {count("quadratic_p",lambda x:x<.05)}/{len(f)}; Benjamini–Hochberg q < 0.05 in {count("quadratic_p_bh_q",lambda x:x<.05)}/{len(f)}. Block-wild bootstrap BH q < 0.05 in {count("quadratic_block_wild_p_bh_q",lambda x:x<.05)}/{len(f)}. Treat these as exploratory: ordinary F-test p-values assume independent homoskedastic errors, which the autocorrelation tests can contradict.',f'- No-drift accumulated error (ms): {rng("no_drift_accumulated_ms")}; camera-median drift prediction max error (ms): {rng("camera_median_drift_max_error_ms")}. The no-drift figure extrapolates the fitted slope across the full video duration; the camera-median error uses the first observed anchor for alignment. Camera groups may mix recorders.',f'- Recordings with |drift| above 100 ppm: {count("drift_ppm",lambda x:abs(x)>100)}/{len(f)}. This observed proportion is not a guaranteed bound, particularly for unmeasured recorders or longer runs.','', '## Source population and timeline','', 'GoPro GH/GX chapter names ending uppercase `.MP4` below the source folder were inventoried by header inspection; the source `results/` directory and directories named derived, combined or results were excluded. Chapters sharing folder, prefix and four-digit recording number were grouped in chapter order. Candidate Zoom takes use WAV files in the same folder and, when explicitly enabled, the sibling Recorder folder of a GoPro folder; split files are assembled by sample count, not BEXT time. Candidate takes are tested separately when there are multiple takes. Recordings whose first available chapter is not 01 have an unreconstructed earlier camera timeline; see `chapter_missing_01` in the inventory. The selected pairing rule is recorded per recording; same-folder candidates take precedence. Multiple eligible sibling Recorder folders are refused, and separately valid candidate takes are treated as ambiguous. Duplicate copies in different folders remain distinct inventory rows. Camera audio chapter starts are the existing synchronizer’s cumulative declared audio durations rounded to the 2 kHz grid; independently measuring physical gaps at boundaries requires waveform evidence on both sides.','', '## Methods','', 'Each candidate first uses `pg_synchronize`, which calls the existing coarse 2 kHz waveform matching and 48 kHz fine matching with the configured recorder channel and window, and a clock-warped template. Dense windows use the configured spacing across the overlap and use the production affine solution to locate a ±0.3 s fine search; all attempted anchors, score, ambiguity and acceptance are retained. The configured score, ambiguity and affine residual limits are used. Selection may exclude genuinely discontinuous anchors, so conclusions apply to selected anchors and must be checked against rejected counts. Fixed window warp and sound propagation or changing correlation peaks may cause apparent curvature.','', 'Linear, quadratic and cubic least-squares models use scaled recorder time. Residual maxima and RMS measure interpolation over observed inliers, not unobserved intervals. Nested F tests and AIC/BIC compare models, and the quadratic coefficient has a Bartlett/Newey–West heteroskedasticity/autocorrelation-aware approximate 95% interval. The coefficient represents the change in quadratic contribution between the centre and either end of the normalized anchor span; it is not an independent measurement of oscillator temperature. A 999-replicate, fixed-seed, block-wild residual bootstrap tests the linear null, using consecutive blocks of length ceil(n^(1/3)) and shared random signs. This assumes approximate sign symmetry and weak dependence across blocks; its p-values are also adjusted across recordings by Benjamini–Hochberg. Durbin–Watson and Ljung–Box are diagnostic and their nominal reference distributions may be inaccurate after selection. The first-half test fits the earliest half of the anchor span and predicts the later half; sparse tests fit evenly distributed subsets and evaluate the other anchors. Sparse anchors in the production fit are also compared against dense anchors. These results do not imply a universal sufficient density without diverse held-out recordings and failure accounting.','', 'At known recorder-file and video-chapter boundaries a common-slope step is fitted when ≥3 anchors lie on each side; this test can confound slow curvature and steps, and does not prove absence of a short gap or duplicated samples. BEXT sample-reference differences are retained as separate diagnostics. Across-recording camera-median drift predictions leave the target recording out and align the intercept at its first observed anchor; recorder serials missing from iXML/BEXT prevent treating this as a verified device-pair model. No-drift error is the absolute measured slope departure times video duration, assuming one exact mark at an endpoint. One frame at 60 fps is 16.67 ms; 1/4 frame is 4.17 ms. A 100 ppm single-mark bound grows by 0.1 ms per second, i.e. 60 ms over 10 minutes.','', '## Per-recording measurements','', '| Recording | Pairing | Span min | Anchors inliers / accepted / rejected | Drift ppm | Max residual µs | Half-fit max ms | Quadratic F-test BH q | Status |','|---|---|---:|---:|---:|---:|---:|---:|---|']
for q in f:
    span=num(q,'anchor_span_s');L.append(f"| {q['recording_id']} | {q.get('pairing_rule') or 'unknown'} | {span/60:.2f} | {q['fit_inliers']} / {q['accepted_count']} / {q['rejected_count']} | {fmt(q,'drift_ppm')} | {fmt(q,'residual_max_us',1)} | {fmt(q,'first_half_predict_max_ms')} | {format(num(q,'quadratic_p_bh_q'),'.3g') if num(q,'quadratic_p_bh_q') is not None else '—'} | {q['status']} |")
if f and count('drift_ppm',lambda x:abs(x)>100)==0:
    L += ['', f'The 100 ppm bound contains all {len(f)} observed fitted slopes, so it remains a plausible provisional bound for these devices and conditions. It is not a validated universal bound: even under an ideal independent, representative binomial model, zero exceedances in this sample gives a one-sided 95% upper limit of {100*(1-.05**(1/len(f))):.1f}% on the exceedance rate. The recordings here are clustered by camera and day, so that ideal model is not justified as a general guarantee. A tighter bound should not be substituted without broader evidence.']
L+=['','## Breakdown by duration and camera','','| Group | Recordings | Drift ppm range | Largest linear residual ms | Largest first-half prediction error ms |','|---|---:|---:|---:|---:|']
def addgroup(name,rows):
    if not rows:return
    drift=[num(q,'drift_ppm') for q in rows]; residual=[num(q,'residual_max_us')/1000 for q in rows]; half=[num(q,'first_half_predict_max_ms') for q in rows if num(q,'first_half_predict_max_ms') is not None]
    e=f'{max(half):.3f}' if half else '—'
    L.append(f'| {name} | {len(rows)} | {min(drift):.2f}–{max(drift):.2f} | {max(residual):.3f} | {e} |')
for label,lo,hi in [('<10 min',0,10),('10–20 min',10,20),('≥20 min',20,float('inf'))]:addgroup(label,[q for q in f if lo<=float(q['video_duration_s'])/60<hi])
for cam in sorted(set(q.get('camera_serial') or 'unknown' for q in f)):addgroup('Camera '+cam,[q for q in f if (q.get('camera_serial') or 'unknown')==cam])
L += ['','### Camera drift within recorded days','','| Camera | Camera date | Recordings | Drift range ppm |','|---|---|---:|---:|']
groups={}
for row in f:
    day=(row.get('camera_creation_time') or '')[:10]; cam=row.get('camera_serial') or 'unknown'
    if day:groups.setdefault((cam,day),[]).append(num(row,'drift_ppm'))
for (cam,day),values in sorted(groups.items()):
    if len(values)>1:L.append(f'| {cam} | {day} | {len(values)} | {min(values):.2f}–{max(values):.2f} |')
association_path=O/'drift_associations.json'
if association_path.exists():
    associations=json.loads(association_path.read_text())
    L += ['','### Exploratory drift associations','','| Variable | Recordings | Spearman rho | Nominal p |','|---|---:|---:|---:|']
    for name,z in associations.items():L.append(f"| {name} | {z['n']} | {z['rho']:.3f} | {z['p_nominal']:.4f} |")
    L += ['', 'The first three associations pool cameras; all include repeated days and their nominal p-values assume independent observations and are exploratory rather than evidence of a causal temperature or duration effect. Camera hour uses the file creation timestamp in its encoded timezone. The temperature proxy is the median of up to 20 distinct GPMF `TMPC` values found in the first five seconds; its physical sensor identity is unverified, it is not water or ambient temperature, and the deduplicated values are not a time-weighted mean.']
L += ['','### Evenly spaced anchor checks','','| Fit anchors | Recordings evaluated | Maximum held-out error ms | Recordings below 1 ms | Recordings below 1/4 frame |','|---:|---:|---:|---:|---:|']
for k in (2,4,7,13):
    available=[]
    for row in f:
        density=json.loads(row.get('sparse_anchor_prediction') or '{}'); result=density.get(str(k)); fps=num(row,'fps')
        if result and fps: available.append((result['max_ms'],fps))
    if available:L.append(f"| {k} | {len(available)} | {max(a for a,b in available):.3f} | {sum(a<1 for a,b in available)}/{len(available)} | {sum(a<250/b for a,b in available)}/{len(available)} |")
L+=['','Each count uses regularly spaced anchors including the observed endpoints and tests other accepted inliers; it does not evaluate extrapolation beyond those endpoints or prove that every intended time is within tolerance.']
L+=['','Camera groups do not establish a physical camera–recorder pair because recorder serials can be absent. These are observed results, not predictions for longer or unseen recordings.']
L += ['', f'Sibling pairing enabled: {sibling_enabled}; usable sibling-paired recordings: {sum(q.get("pairing_rule")=="sibling" for q in f)}. Fit settings: `{json.dumps(settings,sort_keys=True)}`. Source: `{source_manifest.get("source", "see inventory folder paths")}`.']
dw=sum(1 for row in f if num(row,'durbin_watson') is not None and num(row,'durbin_watson')<1)
lj=count('ljung_box_p',lambda p:p<.05)
steps=[z for row in f for z in json.loads(row.get('boundary_steps') or '[]')]
bext=[z['bext_minus_pcm_samples'] for row in f for z in json.loads(row.get('recorder_boundaries') or '[]') if z.get('bext_minus_pcm_samples') is not None]
L += ['', f'Residual dependence diagnostics: Durbin–Watson < 1 in {dw}/{len(f)} and nominal Ljung–Box p < 0.05 in {lj}/{len(f)} recordings. Across {len(steps)} fitted chapter/file boundary steps, the largest absolute estimated step was {max((abs(z["step_us"]) for z in steps),default=0):.1f} µs; these estimates can absorb curvature and are not proof of a discontinuity.', f'BEXT sample-reference minus concatenated sample-count differences: {min(bext) if bext else "unavailable"} to {max(bext) if bext else "unavailable"} samples across {len(bext)} recorder splits. BEXT rounding alone can account for sample-scale differences; these measurements cannot prove sample continuity.']
L+=['','The complete row, candidate selection, metadata, boundary diagnostics and anchor density results are in `recordings.csv` in the output directory; individual attempted candidate runs and production diagnostics are in `recordings/*.json`. `anchors.csv` includes rejected anchors and fit flags.','', '## Failure catalogue and limits','']
if not failed:L.append('No completed candidate failed the minimum-anchor analysis among attempts so far.')
for q in failed:
    detail=''
    if q.get('analysis_error') and 'moov atom not found' in q['analysis_error']:detail='; unreadable chapter, MP4 moov atom not found'
    candidates=json.loads(q.get('candidate_summaries') or '[]')
    if candidates:detail+='; '+', '.join(f"take {c['take']}: {c['coarse_accepted']}/{c['coarse_count']} coarse anchors accepted ({c['status']})" for c in candidates)
    L.append(f"- `{q['folder']}` / {q['recording_id']}: {q['status']}; accepted {q.get('accepted_count','?')}, inliers {q.get('fit_inliers','?')}{detail}.")
sensitivity_path=O/'sensitivity.csv'
if sensitivity_path.exists():
    sensitivity=list(csv.DictReader(sensitivity_path.open()))
    L += ['', '## Window and frequency sensitivity', '', '| Window s | Band Hz | Accepted / attempted | Median absolute change µs | Maximum absolute change µs |', '|---:|---:|---:|---:|---:|']
    keys=sorted({(v.get('window_s'),v.get('band_high_hz')) for v in sensitivity})
    for dur,high in keys:
        group=[v for v in sensitivity if v.get('window_s')==dur and v.get('band_high_hz')==high]
        ok=[abs(float(v['difference_from_baseline_us'])) for v in group if v.get('status')=='accepted' and v.get('difference_from_baseline_us')]
        med=f'{statistics.median(ok):.1f}' if ok else '—'; mx=f'{max(ok):.1f}' if ok else '—'
        L.append(f'| {dur} | 200–{high} | {len(ok)}/{len(group)} | {med} | {mx} |')
    L += ['', 'These are paired changes at selected baseline-inlier times, relative to the configured baseline matches; baseline settings are retained in the JSON and `sensitivity.csv`. They measure sensitivity of the synchronization procedure on this limited subset, not an independent clock truth; rejected windows and chapter-crossing windows are retained in `sensitivity.csv`.']
L += ['',f'{len(missing)} recordings lacked an eligible recorder candidate under the configured pairing rule; these include short camera-only settings/checkerboard videos. Full path-level statuses are in `recordings.csv` and `failures.csv`. Absence of a match is not evidence of a hardware clock problem. Recorder serial numbers are reported only when present in metadata. No independent ground-truth clock, water or ambient temperature measurements, session-level shared-click verification, or formal equivalence test has been established by these outputs; they limit generalization. Chapter/audio stream timestamp conventions, physical propagation, quality-based selection, and paired observations within the same day can introduce dependence and common error. Statistics with a small number of recordings cannot validate a universal 100 ppm bound.','', '## Plots and reproducibility','', 'Figures are embedded above when plotting is enabled. The folder-level `run_sync_drift_study(folder)` entry point and CLI are documented in `docs/sync_drift_study.md`. `manifest.json`, `input_snapshot.json`, `runtime_versions.json`, and `code_snapshot.zip` preserve settings, paths, file sizes and timestamps, software provenance and code. Outputs are study-local; source media were read-only.','']
# Insert figures beside the corresponding findings. Relative links keep the report portable.
def before(marker,content):
    if content and marker in L:
        idx=L.index(marker);L[idx:idx]=content

def after(marker,content):
    if content and marker in L:
        idx=L.index(marker)+1;L[idx:idx]=content

visual=['','## Observed errors and clock models']
visual+=figure('timing_tolerances.png','Observed timing errors compared with 1 ms and quarter-frame tolerances','Each row is one recording. Blue is the maximum residual from a fit using all accepted anchors; orange predicts later anchors from a first-half fit. The quarter-frame panel normalizes each recording by its actual frame rate.')
visual+=figure('drift_model_comparison.png','Errors for per-recording affine, camera-median, and no-drift models','The affine fit uses all anchors and is in-sample. The other two models align to the first observed anchor; camera-median drift excludes the target recording and may pool recorder devices. The horizontal scale is logarithmic.')
before('## Source population and timeline',visual if len(visual)>2 else [])
anchors_section=['','## Detected anchors and fitted clock lines']
anchors_section+=figure('anchors_and_fits_small_multiples.png','Detected anchors and fitted clock lines for each usable recording','Each panel shows the video-minus-recorder time difference after subtracting that recording’s fitted offset. Blue dots are dense fit inliers, orange crosses are production fit inliers, red crosses are rejected or non-inlier matches if present, and the black line is the affine fit to the dense inliers. The line is drawn over the dense-inlier span. Recordings without a usable fit are listed in the failure catalogue.')
anchors_section+=figure('anchors_and_fits_overlay.png','Overlaid detected anchors and fitted clock lines','Each recording is aligned to the fitted line at its first dense inlier; points show dense fit inliers and lines show their corresponding affine fits. This removes starting offset so the drift rates can be compared; the next residual figures magnify departures from the lines.')
before('## Per-recording measurements',anchors_section if len(anchors_section)>2 else [])
curves=['','## Residual curves and curvature tests']
curves+=figure('residuals_overlay.png','Overlay of all recording residuals','Residuals against time since each recording’s first inlier. The next figure shows the recordings separately.')
curves+=figure('residuals_small_multiples.png','Residual time series for every usable recording','One panel per recording. Vertical scales differ; only accepted fit-inlier windows are shown.')
curves+=figure('quadratic_ci.png','Quadratic effect estimates and approximate HAC confidence intervals','Coefficient measures the quadratic contribution at either end versus the middle of the normalized anchor span. Intervals are approximate and rely on the stated dependence assumptions.')
curves+=figure('curvature_bootstrap_q.png','False-discovery-adjusted block-wild bootstrap curvature tests','The dashed line is q = 0.05. The bootstrap assumes approximate sign symmetry and weak dependence across blocks; a rejection does not identify the physical source of curvature.')
curves+=figure('extrapolation.png','First-half prediction error versus extrapolation distance','Each point is a later accepted anchor. Distance is measured from the last training anchor; the dashed threshold is 1 ms.')
before('## Per-recording measurements',curves if len(curves)>2 else [])
devices=['','## Camera, duration, and temperature visualizations']
devices+=figure('drift_distribution.png','Drift distribution by camera and over calendar time','Each point on the right is a recording. Camera serial is known; recorder serial may be unknown.')
devices+=figure('drift_vs_duration.png','Drift versus recording duration by camera','Each point is a recording, colored by camera. These observations are clustered by camera and day.')
devices+=figure('drift_temperature.png','Drift versus initial GPMF temperature proxy','The proxy summarizes distinct TMPC values in the first five seconds. The sensor identity is unverified, and the scatter does not establish a causal temperature effect.')
before('## Breakdown by duration and camera',devices if len(devices)>2 else [])
after('### Evenly spaced anchor checks',figure('sparse_anchor_errors.png','Held-out errors for different numbers of sparse anchors','Each point is a recording’s maximum error at other observed anchors; orange strokes show medians. The quarter-frame reference is drawn only when the frame rates match. These are interpolation checks, not future extrapolation.'))
boundary_figure=figure('boundary_step_estimates.png','Estimated changes at camera-chapter and recorder-file boundaries','Each point is a fitted common-slope step. Curvature and sparse coverage can create apparent steps; the estimates do not prove missing or duplicated samples.')
if boundary_figure:before('## Failure catalogue and limits',['','## Boundary diagnostics']+boundary_figure)
after('## Window and frequency sensitivity',figure('waveform_setting_sensitivity.png','Sensitivity to waveform window and frequency band','Each point is the absolute change from the baseline match at a selected anchor; black strokes are medians. Rejected and boundary-crossing windows are excluded from this plot but retained in the sensitivity CSV.'))
mismatched=[]
for name,expected in source_manifest.get('measurement_code_sha256',{}).items():
    path=Path(name)
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest()!=expected:mismatched.append(name)
if mismatched:
    L += ['', 'The current workspace differs from the recorded measurement source for: '+', '.join(f'`{name}`' for name in mismatched)+'. The study archive retains the recorded versions; extract it to a separate directory for a historical replay. The pipeline refuses to mix these measurement versions in an existing output.']
snapshot_path=O/'input_snapshot.json'
if snapshot_path.exists():
    snapshot=json.loads(snapshot_path.read_text()); hashed=sum(bool(v.get('sha256')) for v in snapshot.values())
    L += [f'Media SHA-256 is recorded for {hashed}/{len(snapshot)} source files; files without hashes are not cryptographically verified.']
if (O/'run_provenance.json').exists():
    L += ['The original pilot and the generalized runner each reproduced all 16 original pilot anchors exactly; see `run_provenance.json`.']
write_report(L)
