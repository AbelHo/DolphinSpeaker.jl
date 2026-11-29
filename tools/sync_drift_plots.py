#!/usr/bin/env python3
"""Additional plots from completed sync-drift results; no media decoding."""
import csv, datetime, json, math, os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/sync_drift_mpl')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

O=Path(os.environ.get('SYNC_DRIFT_OUTPUT','calibration_runs/sync_drift_study'))
BLUE='#2366a2'; ORANGE='#d67828'; GREEN='#168466'; GREY='#6b7280'; RED='#b43f42'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.grid':True,'grid.alpha':.18,'grid.linestyle':':',
                     'figure.facecolor':'white','savefig.facecolor':'white'})

def number(row,key):
    try:
        value=float(row.get(key,''))
        return value if math.isfinite(value) else None
    except (ValueError,TypeError):return None

def save(fig,name):
    fig.tight_layout();fig.savefig(O/name,dpi=160,bbox_inches='tight');plt.close(fig)

def load_anchor_groups():
    path=O/'anchors.csv'
    groups={}
    if not path.exists():return groups
    with path.open() as stream:
        for a in csv.DictReader(stream):
            if a.get('selected_take')!='True' or a.get('anchor_kind') not in ('dense','production'):continue
            t=number(a,'recording_time_s');v=number(a,'video_global_time_s')
            if t is None or v is None:continue
            groups.setdefault((a['folder'],a['recording_id']),[]).append(a)
    return groups

def anchor_and_legacy_plots(fitted,groups):
    series=[]
    for row in fitted:
        aa=groups.get((row['folder'],row['recording_id']),[])
        dense=[a for a in aa if a['anchor_kind']=='dense' and a.get('accepted')=='True' and a.get('fit_inlier')=='True']
        offset=number(row,'offset_s');scale=number(row,'scale')
        if not dense or offset is None or scale is None:continue
        dense.sort(key=lambda a:float(a['recording_time_s']))
        series.append((row,aa,dense,offset,scale))
    if series:
        # Removing the fitted intercept makes the very small clock slopes visible.
        nrows=math.ceil(len(series)/3);fig,axs=plt.subplots(nrows,3,figsize=(15,3.3*nrows),squeeze=False)
        for ax,(row,aa,dense,offset,scale) in zip(axs.flat,series):
            for kind,color,marker,label in [('dense',BLUE,'o','Dense fit inlier'),('production',ORANGE,'+','Production anchor')]:
                pts=[a for a in aa if a['anchor_kind']==kind and a.get('accepted')=='True' and a.get('fit_inlier')=='True']
                if pts:
                    x=np.array([float(a['recording_time_s']) for a in pts]);v=np.array([float(a['video_global_time_s']) for a in pts])
                    ax.scatter(x/60,(v-x-offset)*1000,s=13 if kind=='dense' else 30,color=color,marker=marker,alpha=.8,zorder=3,label=label)
            bad=[a for a in aa if a.get('accepted')!='True' or a.get('fit_inlier')!='True']
            if bad:
                x=np.array([float(a['recording_time_s']) for a in bad]);v=np.array([float(a['video_global_time_s']) for a in bad])
                ax.scatter(x/60,(v-x-offset)*1000,s=28,color=RED,marker='x',label='Rejected / non-inlier',zorder=4)
            x=np.array([float(a['recording_time_s']) for a in dense]);line=np.array([x.min(),x.max()])
            ax.plot(line/60,(scale-1)*line*1000,color='black',lw=1.2,label='Dense affine fit')
            ax.set_title(f"{row['recording_id']}   {float(row['drift_ppm']):+.2f} ppm",fontsize=10)
            ax.set(xlabel='Recorder time (min)',ylabel='Video − recorder − offset (ms)')
        for ax in list(axs.flat)[len(series):]:ax.remove()
        handles=[Line2D([0],[0],marker='o',color='w',markerfacecolor=BLUE,label='Dense fit inlier',markersize=6),Line2D([0],[0],marker='+',color=ORANGE,linestyle='none',label='Production fit inlier',markersize=8),Line2D([0],[0],marker='x',color=RED,linestyle='none',label='Rejected / non-inlier',markersize=7),Line2D([0],[0],color='black',label='Dense affine fit')]
        fig.legend(handles=handles,loc='upper center',ncol=4,frameon=False,bbox_to_anchor=(.5,1.015));fig.suptitle('Detected waveform anchors and fitted clock lines',y=1.03,fontsize=15)
        save(fig,'anchors_and_fits_small_multiples.png')
        fig,ax=plt.subplots(figsize=(10,6));palette=plt.get_cmap('turbo')
        for i,(row,aa,dense,offset,scale) in enumerate(series):
            t=np.array([float(a['recording_time_s']) for a in dense]);v=np.array([float(a['video_global_time_s']) for a in dense]);t0=t[0]
            color=palette(i/max(1,len(series)-1));xx=(t-t0)/60
            ax.plot(xx,(scale-1)*(t-t0)*1000,color=color,lw=1,alpha=.8,label=f"{row['recording_id']} ({float(row['drift_ppm']):+.1f} ppm)")
            ax.scatter(xx,(v-t-offset-(scale-1)*t0)*1000,s=6,color=color,alpha=.65)
        ax.set(xlabel='Recorder time since first dense inlier (min)',ylabel='Video − recorder delay relative to fitted first anchor (ms)',title='Detected anchors and fitted clock drift across recordings')
        ax.legend(loc='upper left',bbox_to_anchor=(1.01,1),fontsize=7,ncol=2,frameon=False);save(fig,'anchors_and_fits_overlay.png')
        fig,ax=plt.subplots(figsize=(10,6))
        for row,aa,dense,offset,scale in series:
            t=np.array([float(a['recording_time_s']) for a in dense]);v=np.array([float(a['video_global_time_s']) for a in dense]);res=(v-offset-scale*t)*1000
            ax.plot((t-t[0])/60,res,alpha=.7,label=row['recording_id'])
        ax.axhline(0,color='black',lw=.5);ax.set(xlabel='Time since first inlier (min)',ylabel='Linear residual (ms)',title='Dense waveform anchors: all measured recordings')
        ax.legend(loc='upper left',bbox_to_anchor=(1.01,1),fontsize=7,ncol=2,frameon=False);save(fig,'residuals_overlay.png')
        fig,axs=plt.subplots(nrows,3,figsize=(14,3*nrows),squeeze=False)
        for ax,(row,aa,dense,offset,scale) in zip(axs.flat,series):
            t=np.array([float(a['recording_time_s']) for a in dense]);v=np.array([float(a['video_global_time_s']) for a in dense]);ax.plot((t-t[0])/60,(v-offset-scale*t)*1000,'.-');ax.axhline(0,color='black',lw=.5);ax.set_title(row['recording_id']);ax.set(xlabel='Minutes',ylabel='Residual (ms)')
        for ax in list(axs.flat)[len(series):]:ax.remove()
        save(fig,'residuals_small_multiples.png')
    curves=[r for r in fitted if all(number(r,k) is not None for k in ('quadratic_effect_us','quadratic_effect_ci_low_us','quadratic_effect_ci_high_us'))]
    if curves:
        fig,ax=plt.subplots(figsize=(9,max(3,.32*len(curves))))
        for i,r in enumerate(curves):ax.plot([float(r['quadratic_effect_ci_low_us']),float(r['quadratic_effect_ci_high_us'])],[i,i],'-');ax.plot(float(r['quadratic_effect_us']),i,'o')
        ax.set_yticks(range(len(curves)),[r['recording_id'] for r in curves]);ax.axvline(0,color='black',lw=.7);ax.set(xlabel='Quadratic coefficient (µs); 95% approximate HAC interval',title='Curvature over normalized half-span');save(fig,'quadratic_ci.png')
    path=O/'extrapolation.csv'
    if path.exists():
        rr=[r for r in csv.DictReader(path.open()) if number(r,'distance_s') is not None and number(r,'absolute_error_ms') is not None]
        if rr:
            fig,ax=plt.subplots(figsize=(8,5));ax.scatter([float(r['distance_s'])/60 for r in rr],[float(r['absolute_error_ms']) for r in rr],s=8,alpha=.5);ax.axhline(1,color='red',label='1 ms');ax.set(xlabel='Distance past training anchors (min)',ylabel='Absolute extrapolation error (ms)');ax.legend();save(fig,'extrapolation.png')
    fig,axs=plt.subplots(1,2,figsize=(11,4));cams=sorted({r.get('camera_serial') or 'unknown' for r in fitted})
    axs[0].boxplot([[float(r['drift_ppm']) for r in fitted if (r.get('camera_serial') or 'unknown')==cam] for cam in cams],tick_labels=cams);axs[0].set(ylabel='Drift (ppm)',xlabel='Camera serial (recorder serial unknown)');axs[0].tick_params(axis='x',rotation=60)
    ordered=sorted([r for r in fitted if r.get('camera_creation_time')],key=lambda r:r['camera_creation_time'])
    if ordered:axs[1].plot([datetime.datetime.fromisoformat(r['camera_creation_time'].replace('Z','+00:00')) for r in ordered],[float(r['drift_ppm']) for r in ordered],'.')
    axs[1].tick_params(axis='x',rotation=35);axs[1].set(ylabel='Drift (ppm)',xlabel='Camera date');save(fig,'drift_distribution.png')
    temp=[r for r in fitted if number(r,'gpmf_initial_tempc_median') is not None]
    if temp:
        fig,ax=plt.subplots(figsize=(8,5))
        for cam in sorted({r.get('camera_serial') or 'unknown' for r in temp}):
            group=[r for r in temp if (r.get('camera_serial') or 'unknown')==cam];ax.scatter([float(r['gpmf_initial_tempc_median']) for r in group],[float(r['drift_ppm']) for r in group],label=cam)
        ax.set(xlabel='Initial GPMF TMPC proxy (°C; sensor identity unverified)',ylabel='Drift (ppm)',title='Drift and initial device temperature proxy');ax.legend(title='Camera serial');save(fig,'drift_temperature.png')

def main():
    rows=list(csv.DictReader((O/'recordings.csv').open()))
    fitted=sorted([r for r in rows if number(r,'drift_ppm') is not None],key=lambda r:float(r['video_duration_s']))
    if not fitted:return
    anchor_and_legacy_plots(fitted,load_anchor_groups())
    names=[r['recording_id'] for r in fitted]; y=np.arange(len(fitted))
    fig,ax=plt.subplots(1,2,figsize=(12,max(6,len(fitted)*.32)),sharey=True)
    for i,r in enumerate(fitted):
        linear=number(r,'residual_max_us'); linear=linear/1000 if linear is not None else None
        predict=number(r,'first_half_predict_max_ms'); fps=number(r,'fps')
        for value,color,marker in ((linear,BLUE,'o'),(predict,ORANGE,'s')):
            if value is None:continue
            ax[0].scatter(value,i,c=color,marker=marker,s=27,zorder=3)
            if fps:ax[1].scatter(value*fps/250,i,c=color,marker=marker,s=27,zorder=3)
    ax[0].axvline(1,color=RED,lw=1.2,ls='--');ax[0].text(1,.985,' 1 ms',transform=ax[0].get_xaxis_transform(),ha='left',va='top',color=RED)
    ax[1].axvline(1,color=RED,lw=1.2,ls='--');ax[1].text(1,.985,' ¼ frame',transform=ax[1].get_xaxis_transform(),ha='left',va='top',color=RED)
    ax[0].set_yticks(y,names);ax[0].invert_yaxis();ax[0].set(xlabel='Maximum error at observed anchors (ms)',title='Millisecond tolerance')
    ax[1].set(xlabel='Fraction of a quarter frame',title='Frame-mapping tolerance')
    ax[0].set_xlim(left=0);ax[1].set_xlim(0,max(1.05,ax[1].get_xlim()[1]))
    fig.legend(handles=[Line2D([0],[0],marker='o',color='w',markerfacecolor=BLUE,label='Linear fit: in-sample',markersize=7),Line2D([0],[0],marker='s',color='w',markerfacecolor=ORANGE,label='First-half fit: later anchors',markersize=7)],loc='upper center',ncol=2,frameon=False,bbox_to_anchor=(.55,1.03))
    fig.suptitle('Observed error by recording',y=1.06,fontsize=14);save(fig,'timing_tolerances.png')

    cams=sorted({r.get('camera_serial') or 'unknown' for r in fitted})
    fig,ax=plt.subplots(figsize=(8.7,5));palette=plt.get_cmap('tab10')
    for i,cam in enumerate(cams):
        group=[r for r in fitted if (r.get('camera_serial') or 'unknown')==cam]
        ax.scatter([float(r['video_duration_s'])/60 for r in group],[float(r['drift_ppm']) for r in group],s=46,color=palette(i%10),alpha=.85,label=cam)
    ax.set(xlabel='Video duration (minutes)',ylabel='Fitted drift (ppm)',title='Fitted drift versus recording duration');ax.legend(title='Camera serial',fontsize=8);save(fig,'drift_vs_duration.png')

    sparse=[]
    for n in (2,4,7,13):
        group=[]
        for r in fitted:
            v=json.loads(r.get('sparse_anchor_prediction') or '{}').get(str(n));fps=number(r,'fps')
            if v and fps:group.append((v['max_ms'],fps))
        if group:sparse.append((n,group))
    if sparse:
        fig,ax=plt.subplots(figsize=(8,5)); rng=np.random.default_rng(20261130)
        for i,(n,group) in enumerate(sparse,1):
            vals=[v for v,_ in group];ax.scatter(i+rng.uniform(-.15,.15,len(vals)),vals,s=28,alpha=.65,color=BLUE,zorder=3)
            ax.plot([i-.22,i+.22],[np.median(vals)]*2,color=ORANGE,lw=2.4,zorder=4)
        ax.axhline(1,color=RED,ls='--',lw=1.2,label='1 ms')
        rates=[fps for _,g in sparse for _,fps in g]
        if rates and max(rates)-min(rates)<.01:
            ax.axhline(250/np.mean(rates),color=GREEN,ls=':',lw=1.6,label='¼ frame')
        ax.set_xticks(range(1,len(sparse)+1),[f'{n}\n(n={len(g)})' for n,g in sparse]);ax.set(xlabel='Evenly spaced fit anchors',ylabel='Maximum held-out error per recording (ms)',title='How sparse anchors predict the remaining observed windows')
        ax.legend(frameon=False);save(fig,'sparse_anchor_errors.png')

    steps=[(r['recording_id'],s) for r in fitted for s in json.loads(r.get('boundary_steps') or '[]')]
    if steps:
        labels=list(dict.fromkeys(n for n,_ in steps));pos={n:i for i,n in enumerate(labels)}
        fig,ax=plt.subplots(figsize=(9,max(4,len(labels)*.45)))
        for typ,color,marker,shift in [('chapter',BLUE,'o',-.12),('recorder',ORANGE,'s',.12)]:
            group=[(n,s) for n,s in steps if s['type']==typ]
            if group:ax.scatter([s['step_us']/1000 for _,s in group],[pos[n]+shift for n,_ in group],marker=marker,s=34,alpha=.8,color=color,label=typ.title(),zorder=3)
        ax.axvline(0,color=GREY,lw=1);ax.set_yticks(range(len(labels)),labels);ax.invert_yaxis();ax.set(xlabel='Estimated common-slope step (ms)',title='Estimated timing steps at known file boundaries');ax.legend(frameon=False);save(fig,'boundary_step_estimates.png')

    qrows=[r for r in fitted if number(r,'quadratic_block_wild_p_bh_q') is not None and number(r,'quadratic_block_wild_p_bh_q')>0]
    if qrows:
        qrows.sort(key=lambda r:float(r['quadratic_block_wild_p_bh_q']))
        fig,ax=plt.subplots(figsize=(8,max(5,len(qrows)*.29))); yy=np.arange(len(qrows)); vals=[float(r['quadratic_block_wild_p_bh_q']) for r in qrows]
        ax.scatter(vals,yy,c=[BLUE if x<.05 else GREY for x in vals],s=35,zorder=3);ax.axvline(.05,color=RED,ls='--',lw=1.2,label='q = 0.05')
        ax.set_xscale('log');ax.set_yticks(yy,[r['recording_id'] for r in qrows]);ax.invert_yaxis();ax.set(xlabel='BH-adjusted block-wild bootstrap q value (log scale)',title='Evidence for curvature under the tested assumptions');ax.legend(frameon=False);save(fig,'curvature_bootstrap_q.png')

    fig,ax=plt.subplots(figsize=(9.5,max(6,len(fitted)*.32)))
    for i,r in enumerate(fitted):
        vals=[(number(r,'residual_max_us'),BLUE,'o',.001),(number(r,'camera_median_drift_max_error_ms'),ORANGE,'s',1),(number(r,'no_drift_first_anchor_max_ms'),GREY,'^',1)]
        for value,color,marker,scale in vals:
            if value is not None and value>0:ax.scatter(value*scale,i,c=color,marker=marker,s=27,zorder=3)
    ax.axvline(1,color=RED,ls='--',lw=1.1,label='1 ms');ax.set_xscale('log');ax.set_yticks(y,names);ax.invert_yaxis();ax.set(xlabel='Maximum observed-anchor error (ms, log scale)',title='Comparing drift choices after alignment')
    handles=[Line2D([0],[0],marker='o',color='w',markerfacecolor=BLUE,label='Per-recording affine (in-sample)',markersize=7),Line2D([0],[0],marker='s',color='w',markerfacecolor=ORANGE,label='Other recordings’ camera-median drift',markersize=7),Line2D([0],[0],marker='^',color='w',markerfacecolor=GREY,label='No drift',markersize=7),Line2D([0],[0],color=RED,linestyle='--',label='1 ms')]
    ax.legend(handles=handles,loc='upper left',bbox_to_anchor=(1.01,1),fontsize=8,frameon=False);save(fig,'drift_model_comparison.png')

    sfile=O/'sensitivity.csv'
    if sfile.exists():
        ss=list(csv.DictReader(sfile.open()));groups={}
        for r in ss:
            if r.get('status')!='accepted':continue
            value=number(r,'difference_from_baseline_us');dur=number(r,'window_s');band=number(r,'band_high_hz')
            if value is not None and dur is not None and band is not None:groups.setdefault((dur,band),[]).append(abs(value))
        if groups:
            keys=sorted(groups);fig,ax=plt.subplots(figsize=(8,4.8));rng=np.random.default_rng(20261130)
            for i,key in enumerate(keys,1):
                vals=groups[key];color=BLUE if key[1]<=2000 else ORANGE
                ax.scatter(i+rng.uniform(-.16,.16,len(vals)),vals,alpha=.55,s=24,color=color,zorder=3)
                ax.plot([i-.22,i+.22],[np.median(vals)]*2,color='black',lw=2.2,zorder=4)
            ax.set_xticks(range(1,len(keys)+1),[f'{int(d)} s\n200–{int(b)} Hz\n(n={len(groups[(d,b)])})' for d,b in keys]);ax.set(xlabel='Alternative window and band',ylabel='Absolute difference from baseline (µs)',title='Sensitivity of matched times to waveform settings');save(fig,'waveform_setting_sensitivity.png')
    print('Wrote additional visualizations')
if __name__=='__main__':main()
