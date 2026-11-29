#!/usr/bin/env python3
"""Summarize measured anchors; no source audio/video is modified."""
import csv, glob, json, math, os, sys, traceback, datetime
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/sync_drift_mpl')
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=Path(os.environ.get('SYNC_DRIFT_OUTPUT','calibration_runs/sync_drift_study'))
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path('tools').resolve()))
import media_identity

def log(op,e):
    try:
        with open(os.environ.get('SYNC_DRIFT_ERROR_LOG','docs/error.log'),'a') as f: f.write(f'\n{datetime.datetime.now(datetime.timezone.utc).isoformat()} pid={os.getpid()} sync_drift_analyze {op}: {type(e).__name__}: {e}\n{traceback.format_exc()}\n')
    except Exception as le: print('Cannot log error:',le,file=sys.stderr)
def scalar(v):
    if isinstance(v,(dict,list,tuple)): return json.dumps(v,allow_nan=False)
    return v

def csvout(path,rows):
    if not rows: return
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows([{k:scalar(v) for k,v in row.items()} for row in rows])
def fit(x,y,degree=1):
    # Normalized powers improve condition and make higher terms interpretable.
    center=(x.min()+x.max())/2; span=max((x.max()-x.min())/2,1.)
    z=(x-center)/span; X=np.column_stack([z**j for j in range(degree+1)])
    beta=np.linalg.lstsq(X,y-x,rcond=None)[0]; resid=(y-x)-X@beta
    return X,beta,resid,center,span
def ftest(r1,r2,extra):
    n=len(r1); df=n-(2+extra)
    if df<=0:return None
    rss1=float(r1@r1); rss2=float(r2@r2)
    if rss2<=0:return None
    return float(stats.f.sf(max(0.,(rss1-rss2)/extra)/(rss2/df),extra,df))
def hac_quad_ci(X,b,r):
    # Bartlett/Newey-West covariance to give a dependence-aware approximate CI.
    n=len(r); bread=np.linalg.pinv(X.T@X); xe=X*r[:,None]; meat=xe.T@xe
    lag=min(int(4*(n/100)**(2/9)),n-1)
    for k in range(1,lag+1):
        g=xe[k:].T@xe[:-k];meat+=(1-k/(lag+1))*(g+g.T)
    se=np.sqrt(max(0,(bread@meat@bread)[2,2]))
    return float(b[2]),float(b[2]-1.96*se),float(b[2]+1.96*se)
def block_wild_p(xmat_quad, residual, observed, seed):
    # Conditional wild-block null: common sign within consecutive blocks.
    # Not exact under arbitrary correlation or asymmetry; retain alongside nominal F.
    n=len(residual); length=max(2,math.ceil(n**(1/3)))
    rng=np.random.default_rng(seed); inv=np.linalg.pinv(xmat_quad)
    blocks=np.arange(n)//length
    signs=rng.choice([-1.,1.],size=(999,int(blocks[-1])+1))[:,blocks]
    samples=(residual[None,:]*signs)@inv[2,:]
    return float((1+np.count_nonzero(np.abs(samples)>=abs(observed)))/1000)

def lb(resid,lag):
    n=len(resid); lag=min(lag,n//5)
    if lag<1:return None
    r=resid-resid.mean(); den=r@r
    if den==0:return None
    Q=n*(n+2)*sum((r[k:]@r[:-k]/den)**2/(n-k) for k in range(1,lag+1))
    return float(stats.chi2.sf(Q,lag))
def rational(s):
    try:
        a,b=s.split('/');return float(a)/float(b)
    except Exception:return None

def hdr(p):
    # RIFF header only: BEXT description/origin, origination timestamp, iXML.
    import struct
    out={}
    with open(p,'rb') as f:
        if f.read(4)!=b'RIFF':return out
        f.seek(12)
        while True:
            h=f.read(8)
            if len(h)<8:break
            id,n=struct.unpack('<4sI',h); start=f.tell()
            if id==b'bext' and n>=346:
                q=f.read(min(n,602)); dec=lambda a,b:q[a:b].split(b'\0')[0].decode('utf-8','replace').strip()
                out.update(bext_description=dec(0,256),bext_originator=dec(256,288),bext_originator_reference=dec(288,320),bext_datetime=dec(320,330)+' '+dec(330,338))
            elif id==b'iXML' and n<2_000_000:
                s=f.read(n).decode('utf-8','replace')
                import re
                for tag in ('DEVICE_MODEL','DEVICE_SERIAL','PROJECT','SCENE','TAKE','NOTE'):
                    m=re.search(r'<'+tag+r'>(.*?)</'+tag+r'>',s,re.S)
                    if m:out['ixml_'+tag.lower()]=m.group(1).strip()
            f.seek(start+n+(n%2))
    return out

def choose_candidate(candidates):
    """Refuse to choose when multiple independently valid takes could match."""
    def rank(d):
        fit=d.get('dense_fit',{}); count=sum(bool(a.get('fit_inlier')) for a in d.get('dense_anchors',[]))
        return (fit.get('status')=='valid',count,-float(fit.get('rms_residual_s',1e10)))
    if not candidates:return None,False
    return max(candidates,key=rank),sum(d.get('dense_fit',{}).get('status')=='valid' for d in candidates)>1

def main():
    inv=list(csv.DictReader(open(O/'inventory.csv')))
    cache_path=O/'media_metadata.json'
    metadata_cache=json.loads(cache_path.read_text()) if cache_path.exists() else {}
    raw=[]
    for p in glob.glob(str(O/'recordings/*.json')):
        try:
            d=json.load(open(p));d['_json']=p;raw.append(d)
        except Exception as e:log('read '+p,e)
    index={}
    for d in raw:index.setdefault((d['job']['folder'],tuple(d['job']['videos'])),[]).append(d)
    summaries=[];anchors=[]; series=[]; curves=[]; failures=[]; distances=[]
    prediction_sets={}
    analyses=set(json.loads(os.environ.get('SYNC_DRIFT_ANALYSES','[\"curvature\",\"prediction\",\"boundaries\",\"temperature\"]')))
    temp_path=O/'temperature_proxy.csv'
    temperature={q['video_file']:q for q in csv.DictReader(temp_path.open())} if 'temperature' in analyses and temp_path.exists() else {}
    for r in inv:
        vids=json.loads(r['video_files']); candidates=index.get((r['folder'],tuple(vids)),[])
        # Select separately attempted takes; refuse multiple independently valid matches.
        best,ambiguous=choose_candidate(candidates)
        fps=rational(json.loads(r['fps'])[0]); s={'folder':r['folder'],'recording_id':r['recording_id'],'video_files':vids,'chapters':json.loads(r['chapters']),'video_duration_s':float(r['video_duration_s']),'fps':fps,'candidate_takes':json.loads(r.get('candidate_recorder_takes') or r['same_folder_recorder_takes']),'pairing_rule':r.get('pairing_rule','same_folder' if int(r['n_candidate_takes']) else 'none'),'pairing_error':r.get('pairing_error') or None,'candidate_attempts':len(candidates),'chapter_missing_01':r['chapter_missing_01'],'status':'not_processed'}
        if vids[0] in temperature:
            temp=temperature[vids[0]];s['gpmf_initial_tempc_median']=float(temp['tempc_median']) if temp.get('tempc_median') else None;s['gpmf_temperature_status']=temp['status']
        try:
            ident=metadata_cache.get(vids[0])
            if ident is None:
                ident=media_identity.identify(vids[0]); metadata_cache[vids[0]]=ident
            gp=ident.get('gpmf') or ident.get('gpmf_identity') or {}
            s['camera_identity']=ident.get('camera_identity',ident.get('camera',{})); s['camera_gpmf']=gp; s['camera_creation_time']=ident.get('creation_time');
            # Keep the full identity because schemas may nest identity differently.
            s['media_identity']=ident; s['camera_serial']=ident.get('camera_key'); s['camera_setting']=ident.get('setting_identity'); s['camera_stabilisation']=ident.get('stabilisation')
            rig_parts={part for part in Path(r['folder']).parts if part in ('A','B')}
            s['rig_folder_label']=next(iter(rig_parts)) if len(rig_parts)==1 else None
        except Exception as e:log('camera metadata '+vids[0],e);s['metadata_error']=str(e)
        if best is None:
            s['status']='ambiguous_sibling_folders' if r.get('pairing_rule')=='ambiguous_sibling_folders' else ('no_same_folder_recorder' if not int(r['n_candidate_takes']) else 'not_processed')
            failures.append({'recording_id':r['recording_id'],'folder':r['folder'],'status':s['status']})
            summaries.append(s);continue
        job=best['job']; prod=best.get('production',{}); dfit=best.get('dense_fit',{}); all_a=best.get('dense_anchors',[])
        s['candidate_summaries']=[{'take':d['job']['take'],'status':d.get('production',{}).get('status','analysis_failed' if d.get('error') else 'unknown'),'coarse_count':len(d.get('production',{}).get('coarse_anchors',[])),'coarse_accepted':sum(bool(z.get('accepted')) for z in d.get('production',{}).get('coarse_anchors',[])),'error':d.get('error')} for d in candidates]
        s.update(selected_take=None if ambiguous else job['take'],recorder_files=None if ambiguous else job['recorders'],attempt_json=best['_json'],production_status=prod.get('status'),status=dfit.get('status','analysis_failed' if best.get('error') else prod.get('status','unknown')),analysis_error=best.get('error'),accepted_count=sum(bool(a.get('accepted')) for a in all_a),rejected_count=sum(not a.get('accepted',False) for a in all_a),fit_inliers=sum(bool(a.get('fit_inlier')) for a in all_a))
        import re
        split_parts=[re.search(r'_(\d{4})\.WAV$',Path(p).name) for p in job['recorders']]
        split_numbers=sorted(int(m.group(1)) for m in split_parts if m)
        s['recorder_split_numbers']=split_numbers
        s['recorder_split_gap']=bool(split_numbers and split_numbers != list(range(1,max(split_numbers)+1)))
        if best.get('recorder_infos') and not ambiguous:
            q=best['recorder_infos'][0];h=hdr(job['recorders'][0]);s.update(recorder_channels=q['channels'],recorder_fs=q['fs'],recorder_bits=q['bits'],recorder_header=h,recorder_type=h.get('bext_originator','unknown'),recorder_serial=h.get('ixml_device_serial') or h.get('bext_originator_reference') or None,recorder_boundaries=best.get('boundaries'))
        for attempt in candidates:
            production=attempt.get('production',{})
            for kind,arr in [('dense',attempt.get('dense_anchors',[])),('production',production.get('anchors',[])),('coarse',production.get('coarse_anchors',[]))]:
                for a in arr:
                    a=dict(a)
                    if not a.get('audio_file') and a.get('recording_time_s') is not None:
                        eligible=[q for q in attempt.get('recorder_infos',[]) if q['start_sample']/q['fs']<=a['recording_time_s']]
                        if eligible:a['audio_file']=eligible[-1]['path']
                    if not a.get('video_file') and isinstance(a.get('video_global_time_s'),(int,float)):
                        eligible=[q for q in attempt.get('video_infos',[]) if q.get('global_start_s',0)<=a['video_global_time_s']]
                        if eligible:a['video_file']=eligible[-1]['path']
                    m=re.match(r'(?:GH|GX)(\d{2})\d{4}\.MP4$',Path(a.get('video_file','')).name)
                    a['chapter']=int(m.group(1)) if m else None
                    anchors.append({'recording_id':r['recording_id'],'folder':r['folder'],'take':attempt['job']['take'],'pairing_rule':attempt['job'].get('pairing_rule',s['pairing_rule']),'selected_take':attempt is best and not ambiguous,'anchor_kind':kind,**a})
        if ambiguous:
            s.update(accepted_count=None,rejected_count=None,fit_inliers=None,recorder_split_numbers=None,recorder_split_gap=None)
            s['status']='ambiguous_multiple_takes'
            s['analysis_error']='More than one recorder take yielded a valid dense fit; no take was selected.'
            failures.append({'recording_id':r['recording_id'],'folder':r['folder'],'status':s['status'],'error':s['analysis_error'],'attempts':len(candidates)})
            summaries.append(s);continue
        aa=[a for a in all_a if a.get('accepted') and a.get('fit_inlier') and math.isfinite(a.get('video_global_time_s',float('nan')))]
        if len(aa)<8:
            failures.append({'recording_id':r['recording_id'],'folder':r['folder'],'status':s['status'],'production_status':prod.get('status'),'error':best.get('error'),'accepted':len(aa),'attempts':len(candidates)})
            summaries.append(s);continue
        aa.sort(key=lambda z:z['recording_time_s']); x=np.array([a['recording_time_s'] for a in aa]); y=np.array([a['video_global_time_s'] for a in aa])
        X,b,e,cen,span=fit(x,y);rss=float(e@e);n=len(x)
        s.update(offset_s=float(b[0]-b[1]*cen/span),scale=float(1+b[1]/span),drift_ppm=float(b[1]/span*1e6),residual_rms_us=float(np.sqrt(np.mean(e*e))*1e6),residual_max_us=float(np.max(np.abs(e))*1e6),residual_max_frames=float(np.max(np.abs(e))*fps) if fps else None,anchor_span_s=float(x[-1]-x[0]),durbin_watson=float(np.sum(np.diff(e)**2)/rss) if rss else None,ljung_box_p=lb(e,10),no_drift_accumulated_ms=float(abs(b[1]/span)*s['video_duration_s']*1000))
        s['no_drift_first_anchor_max_ms']=float(np.max(np.abs((y-y[0])-(x-x[0])))*1000)
        if 'curvature' in analyses:
            X2,b2,e2,_,_=fit(x,y,2); X3,b3,e3,_,_=fit(x,y,3)
            rss2=float(e2@e2);rss3=float(e3@e3)
            aic=lambda rss,k: n*math.log(max(rss/n,1e-30))+2*k
            bic=lambda rss,k: n*math.log(max(rss/n,1e-30))+math.log(n)*k
            q,qlo,qhi=hac_quad_ci(X2,b2,e2)
            import hashlib
            seed=int(hashlib.sha256((r['folder']+r['recording_id']).encode()).hexdigest()[:8],16)
            block_p=block_wild_p(X2,e,q,seed)
            s.update(quadratic_p=ftest(e,e2,1),quadratic_block_wild_p=block_p,cubic_p=ftest(e,e3,2),quadratic_effect_us=q*1e6,quadratic_effect_frames=q*fps if fps else None,quadratic_effect_ci_low_us=qlo*1e6,quadratic_effect_ci_high_us=qhi*1e6,quadratic_delta_aic=aic(rss2,3)-aic(rss,2),quadratic_delta_bic=bic(rss2,3)-bic(rss,2),cubic_delta_aic=aic(rss3,4)-aic(rss,2),cubic_delta_bic=bic(rss3,4)-bic(rss,2))
            curves.append((r['recording_id'],q*1e6,qlo*1e6,qhi*1e6))
        if 'prediction' in analyses:
            mid=(x.min()+x.max())/2; tr=x<=mid; te=~tr
            if tr.sum()>=3 and te.sum()>=3:
                coef=np.polyfit(x[tr],y[tr]-x[tr],1);pred=(y[te]-x[te])-np.polyval(coef,x[te]);s['first_half_predict_max_ms']=float(np.max(np.abs(pred))*1000);s['first_half_predict_rms_ms']=float(np.sqrt(np.mean(pred**2))*1000)
                for xx,err in zip(x[te],pred):distances.append({'recording_id':r['recording_id'],'distance_s':float(xx-x[tr][-1]),'absolute_error_ms':float(abs(err)*1000),'fps':fps})
            pa=[a for a in prod.get('anchors',[]) if a.get('accepted') and a.get('fit_inlier')]
            if len(pa)>=2:
                px=np.array([a['recording_time_s'] for a in pa]);py=np.array([a['video_global_time_s'] for a in pa]);bb=np.polyfit(px,py-px,1);err=(y-x)-np.polyval(bb,x)
                s['production_predict_max_ms']=float(np.max(np.abs(err))*1000);s['production_predict_rms_ms']=float(np.sqrt(np.mean(err**2))*1000)
            density={}
            for count in (2,4,7,13):
                if len(x)<=count+1: continue
                ix=np.unique(np.round(np.linspace(0,len(x)-1,count)).astype(int)); train=np.zeros(len(x),dtype=bool);train[ix]=True
                ab=np.polyfit(x[train],(y-x)[train],1); err=(y-x)[~train]-np.polyval(ab,x[~train])
                density[str(count)]={'heldout_count':int(len(err)),'max_ms':float(np.max(np.abs(err))*1000),'rms_ms':float(np.sqrt(np.mean(err**2))*1000)}
            s['sparse_anchor_prediction']=density
            prediction_sets[(s['folder'],s['recording_id'])]=(x,y)
        if 'boundaries' in analyses:
            boundaries=[]
            for typ,t in [('recorder',q['pcm_start_sample']/best['recorder_infos'][0]['fs']) for q in best.get('boundaries',[])]+ [('chapter',(v['global_start_s']-s['offset_s'])/s['scale']) for v in best['video_infos'][1:]]:
                indicator=(x>=t).astype(float)
                if indicator.sum()<3 or (1-indicator).sum()<3:continue
                xb=np.column_stack((X,indicator));bb=np.linalg.lstsq(xb,y-x,rcond=None)[0];err=(y-x)-xb@bb
                boundaries.append(dict(type=typ,time_s=float(t),step_us=float(bb[-1]*1e6),p=ftest(e,err,1)))
            s['boundary_steps']=boundaries
        series.append((r['recording_id'],x,e));summaries.append(s)
    rig_by_camera={}
    for rec in summaries:
        if rec.get('camera_serial') and rec.get('rig_folder_label'):
            rig_by_camera.setdefault(rec['camera_serial'],set()).add(rec['rig_folder_label'])
    for rec in summaries:
        options=rig_by_camera.get(rec.get('camera_serial'),set())
        if rec.get('rig_folder_label'):
            rec['rig_inferred']=rec['rig_folder_label'];rec['rig_inference_source']='explicit folder label'
        elif len(options)==1:
            rec['rig_inferred']=next(iter(options));rec['rig_inference_source']='camera serial seen in explicitly labeled folder; not a recorder serial'
    # Leave-one-recording-out camera-group drift: serial-less recorder identity remains unknown.
    fitted=[s for s in summaries if 'drift_ppm' in s]
    for s in fitted:
        peers=[z['drift_ppm'] for z in fitted if z is not s and z.get('camera_serial') and z.get('camera_serial')==s.get('camera_serial')]
        if peers and 'prediction' in analyses:
            d=float(np.median(peers)); s['other_recordings_camera_median_ppm']=d
            x,y=prediction_sets[(s['folder'],s['recording_id'])];err=(y-y[0])-(1+d*1e-6)*(x-x[0])
            s['camera_median_drift_max_error_ms']=float(np.max(np.abs(err))*1000)
    # Exploratory rank associations; recordings within camera/day are dependent.
    associations={}
    for label,xfn in [('duration_minutes',lambda z:float(z['video_duration_s'])/60),
                       ('camera_hour_utc',lambda z:datetime.datetime.fromisoformat(z['camera_creation_time'].replace('Z','+00:00')).hour+datetime.datetime.fromisoformat(z['camera_creation_time'].replace('Z','+00:00')).minute/60),
                       ('gpmf_initial_tempc_proxy',lambda z:float(z['gpmf_initial_tempc_median']))]:
        pairs=[]
        for row in fitted:
            try:pairs.append((xfn(row),row['drift_ppm']))
            except (KeyError,ValueError,TypeError):continue
        if len(pairs)>=5 and len(set(v[0] for v in pairs))>1:
            rho,p=stats.spearmanr([a for a,b in pairs],[b for a,b in pairs]);associations[label]={'n':len(pairs),'rho':float(rho),'p_nominal':float(p)}
    for camera in sorted({r.get('camera_serial') for r in fitted if r.get('camera_serial')}):
        pairs=[(r['gpmf_initial_tempc_median'],r['drift_ppm']) for r in fitted if r.get('camera_serial')==camera and r.get('gpmf_initial_tempc_median') is not None]
        if len(pairs)>=5 and len(set(a for a,b in pairs))>1:
            rho,p=stats.spearmanr([a for a,b in pairs],[b for a,b in pairs]);associations['gpmf_tempc_'+camera]={'n':len(pairs),'rho':float(rho),'p_nominal':float(p)}
    (O/'drift_associations.json').write_text(json.dumps(associations,indent=2,allow_nan=False))
    # Benjamini-Hochberg controls false discovery rate across recordings, subject to test assumptions.
    for key in ('quadratic_p','quadratic_block_wild_p','cubic_p'):
        eligible=sorted((s[key],i) for i,s in enumerate(summaries) if isinstance(s.get(key),float))
        q=1.0
        for rank in range(len(eligible),0,-1):
            p,i=eligible[rank-1]; q=min(q,p*len(eligible)/rank); summaries[i][key+'_bh_q']=q
    cache_path.write_text(json.dumps(metadata_cache,indent=2))
    import hashlib
    summary_dir=O/'recording_summaries'; summary_dir.mkdir(exist_ok=True)
    for rec in summaries:
        name=rec['recording_id']+'_'+hashlib.sha256(rec['folder'].encode()).hexdigest()[:8]+'.json'
        (summary_dir/name).write_text(json.dumps(rec,indent=2,allow_nan=False))
    csvout(O/'recordings.csv',summaries);csvout(O/'anchors.csv',anchors);csvout(O/'failures.csv',failures);csvout(O/'extrapolation.csv',distances)
    sensitivity=[]
    sensitivity_settings=json.loads((O/'settings.json').read_text()) if (O/'settings.json').exists() else {}
    for p in glob.glob(str(O/'sensitivity/*.json')):
        d=json.load(open(p))
        for row in d.get('results',[]):sensitivity.append({'source':d['source'],'baseline_window_s':sensitivity_settings.get('window_s',6),'baseline_band_high_hz':sensitivity_settings.get('dense_band_high_hz',10000),**row})
    csvout(O/'sensitivity.csv',sensitivity)
    if series and os.environ.get('SYNC_DRIFT_PLOTS','1')=='1':
        fig,ax=plt.subplots(figsize=(10,6))
        for name,x,e in series:ax.plot((x-x[0])/60,e*1000,alpha=.7,label=name)
        ax.axhline(0,color='k',lw=.5);ax.set(xlabel='Time since first inlier (min)',ylabel='Linear residual (ms)',title='Dense waveform anchors: all measured recordings')
        ax.legend(loc='upper left',bbox_to_anchor=(1.02,1),fontsize=7,ncol=2,frameon=False)
        fig.tight_layout();fig.savefig(O/'residuals_overlay.png',dpi=160,bbox_inches='tight');plt.close(fig)
        rows=math.ceil(len(series)/3);fig,axs=plt.subplots(rows,3,figsize=(14,3*rows),squeeze=False)
        for ax,(name,x,e) in zip(axs.flat,series):ax.plot((x-x[0])/60,e*1000,'.-');ax.axhline(0,color='k',lw=.5);ax.set_title(name);ax.set(xlabel='Minutes',ylabel='Residual (ms)')
        for ax in list(axs.flat)[len(series):]:ax.remove()
        fig.tight_layout();fig.savefig(O/'residuals_small_multiples.png',dpi=140);plt.close(fig)
        if curves:
            fig,ax=plt.subplots(figsize=(9,max(3,.32*len(curves))))
            for i,(name,q,lo,hi) in enumerate(curves):ax.plot([lo,hi],[i,i],'-');ax.plot(q,i,'o');
            ax.set_yticks(range(len(curves)),[v[0] for v in curves]);ax.axvline(0,color='k',lw=.7);ax.set(xlabel='Quadratic coefficient (µs); 95% approximate HAC interval',title='Curvature over normalized half-span');fig.tight_layout();fig.savefig(O/'quadratic_ci.png',dpi=150);plt.close(fig)
        if distances:
            fig,ax=plt.subplots(figsize=(8,5));ax.scatter([d['distance_s']/60 for d in distances],[d['absolute_error_ms'] for d in distances],s=8,alpha=.5);ax.axhline(1,color='red',label='1 ms');ax.set(xlabel='Distance past training anchors (min)',ylabel='Absolute extrapolation error (ms)');ax.legend();fig.tight_layout();fig.savefig(O/'extrapolation.png',dpi=150);plt.close(fig)
        fitted=[s for s in summaries if 'drift_ppm' in s]; fig,axs=plt.subplots(1,2,figsize=(11,4));groups=sorted(set(s.get('camera_serial') or 'unknown' for s in fitted));axs[0].boxplot([[s['drift_ppm'] for s in fitted if (s.get('camera_serial') or 'unknown')==g] for g in groups],tick_labels=groups);axs[0].set(ylabel='Drift (ppm)',xlabel='Camera serial (recorder serial unknown)');axs[0].tick_params(axis='x',rotation=60);ordered=sorted([s for s in fitted if s.get('camera_creation_time')],key=lambda s:s['camera_creation_time']);axs[1].plot([datetime.datetime.fromisoformat(s['camera_creation_time'].replace('Z','+00:00')) for s in ordered],[s['drift_ppm'] for s in ordered],'.');axs[1].tick_params(axis='x',rotation=35);axs[1].set(ylabel='Drift (ppm)',xlabel='Camera date');fig.tight_layout();fig.savefig(O/'drift_distribution.png',dpi=150);plt.close(fig)
        temp_rows=[z for z in fitted if z.get('gpmf_initial_tempc_median') is not None]
        if temp_rows:
            fig,ax=plt.subplots(figsize=(8,5))
            for cam in sorted({z.get('camera_serial') or 'unknown' for z in temp_rows}):
                group=[z for z in temp_rows if (z.get('camera_serial') or 'unknown')==cam]
                ax.scatter([z['gpmf_initial_tempc_median'] for z in group],[z['drift_ppm'] for z in group],label=cam)
            ax.set(xlabel='Initial GPMF TMPC proxy (°C; sensor identity unverified)',ylabel='Drift (ppm)',title='Drift and initial device temperature proxy');ax.legend(title='Camera serial');fig.tight_layout();fig.savefig(O/'drift_temperature.png',dpi=150);plt.close(fig)
    print(json.dumps({'inventory_recordings':len(inv),'attempts':len(raw),'measured_recordings':len(series),'missing_or_failed':len(failures)}))
if __name__=='__main__':main()
