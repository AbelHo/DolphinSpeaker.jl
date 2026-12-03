#!/usr/bin/env python3
"""Blinded April review packet, validated recording-coordinate overlay and split filter."""
import argparse, csv, hashlib, json, math, random, shutil, sys
from collections import Counter
from pathlib import Path
import numpy as np
import soundfile as sf
from scipy.signal import spectrogram
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / 'dugong_chirp_trill_20261201'
sys.path[:0] = [str(OLD / 'precision_followup'), str(OLD)]
from data import april_files, rows, source_path
from corpus import SR

REVIEW = HERE / 'artifacts' / 'review'
GROUPS = 'ABCD'
CLASSES = {'chirp','trill','other tonal','pulse only','persistent harmonic/engine-like sound','diffuse/background','uncertain'}

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def dump(path, obj):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + '\n')

def choose(rng, xs, n):
    if len(xs) < n: raise ValueError(f'need {n}, have {len(xs)}')
    return rng.sample(xs, n)

def build(args):
    out = Path(args.output).resolve(); private = Path(args.private).resolve()
    if out.exists() or private.exists(): raise SystemExit('Output exists; choose new paths to preserve the draw')
    if out == private or out in private.parents or private in out.parents: raise SystemExit('Public and private paths must be separate')
    rng = random.Random(args.seed); files = april_files(); selected = []
    for g in range(4):
        fs = [f for f in files if f.fold == g and f.region.end > 20*SR]
        controls = []
        for typ in ('chirp','trill'):
            pool = [(f, x) for f in fs for x in f.truth if x.kind == typ]
            chosen = choose(rng, pool, min(2, len(pool)))
            controls += [(f, [x.start,x.end,x.low,x.high], 'control', {'selection':str(x.selection), 'kind':x.kind}) for f,x in chosen]
        # Redistribute any missing control subtype within the pair.
        if len(controls) < 4:
            existing = {(f.key, d['selection']) for f,_,_,d in controls}
            pool = [(f,x) for f in fs for x in f.truth if (f.key,str(x.selection)) not in existing]
            controls += [(f,[x.start,x.end,x.low,x.high],'control',{'selection':str(x.selection),'kind':x.kind}) for f,x in choose(rng,pool,4-len(controls))]
        selected += [(g,*x) for x in controls]
        # Sample recordings first to avoid taking every candidate from one bout.
        shuffled = fs[:]; rng.shuffle(shuffled); candidates = []
        for f in shuffled:
            box = rows(f,g)
            if not len(box): continue
            # Exclude anything near a marked target; these are Raven-unmatched, not verified negatives.
            near = np.zeros(len(box),bool)
            for x in f.truth: near |= (box[:,0] < x.end + .25) & (box[:,1] > x.start - .25)
            valid = np.flatnonzero(~near)
            if not len(valid): continue
            indices = set(rng.sample(valid.tolist(), min(25,len(valid))))
            indices.update(valid[np.argsort(box[valid,4])[-min(5,len(valid)):]].tolist())
            for i in indices: candidates.append((f,box[i].tolist(),int(i)))
        if len(candidates)<8: raise ValueError('insufficient candidates')
        candidates.sort(key=lambda t:t[1][4], reverse=True)
        taken=[]; used=set()
        def take(candidate, category):
            f,b,i = candidate; used.add((f.key,i)); taken.append((g,f,b,category,{'row':i,'score':b[4], 'source_shard':str(source_path(f,g,'base')), 'shard_sha256':sha(source_path(f,g,'base'))}))
        # Upper tail, favor distinct recordings.
        for c in candidates:
            if len(taken)==3: break
            if c[0].key not in {z[1].key for z in taken}: take(c,'upper_tail')
        for _,f,b,_,_ in [(g,*x) for x in controls[:3]]:
            available = [c for c in candidates if (c[0].key,c[2]) not in used]
            # Duration/frequency similarity; detector score was not available for true boxes.
            def distance(c):
                q=c[1]; return abs(math.log(max(.01,q[1]-q[0])/max(.01,b[1]-b[0])))+abs((q[2]+q[3]-b[2]-b[3])/16000)+(0 if c[0].key==f.key else .25)
            take(min(available,key=distance),'similar')
        for c in choose(rng,[c for c in candidates if (c[0].key,c[2]) not in used],2): take(c,'uniform_sampled_ids')
        selected += taken
        # Uniform over legal start samples, weighted by each recording's duration.
        lengths=[f.region.end-20*SR+1 for f in fs]
        for _ in range(2):
            n=rng.randrange(sum(lengths))
            for f,length in zip(fs,lengths):
                if n<length: break
                n-=length
            selected.append((g,f,[n/SR,(n+20*SR)/SR,250,16000],'continuous',{'start_probability':1/sum(lengths)}))
    assert len(selected)==56
    repeats=choose(rng,list(range(56)),8)
    order=list(range(56))+repeats; rng.shuffle(order)
    out.mkdir(parents=True); private.mkdir(parents=True)
    (out/'audio').mkdir(); (out/'images').mkdir()
    shutil.copy(HERE/'review.html',out/'index.html')
    key={}; public=[]
    for j,idx in enumerate(order):
        group,f,b,category,detail=selected[idx]; ident=f'I{j+1:03d}'
        a,z,lo,hi=b[:4]; continuous=category=='continuous'
        start=max(0,round((a if continuous else max(0,(a+z)/2-max(2,(z-a)/2+1)))*SR))
        stop=min(f.region.end,round((z if continuous else min(f.region.end/SR,(a+z)/2+max(2,(z-a)/2+1)))*SR))
        with sf.SoundFile(f.recording.path) as audio:
            audio.seek(start); pcm=audio.read(stop-start,dtype='float32')
        if len(pcm)!=stop-start: raise IOError(f.key)
        sf.write(out/'audio'/f'{ident}.wav',pcm,SR,subtype='PCM_16')
        fig,axs=plt.subplots(2,1,figsize=(11,5),layout='constrained')
        freq,t,p=spectrogram(pcm,SR,nperseg=1024,noverlap=832,mode='psd')
        db=10*np.log10(np.maximum(p,1e-15)); upper=min(16000,SR/2)
        for ax,low,high in [(axs[0],250,upper),(axs[1],max(0,lo-1500),min(upper,hi+1500))]:
            mask=(freq>=low)&(freq<=high); ax.pcolormesh(t,freq[mask]/1000,db[mask],shading='auto',cmap='magma',vmin=-115,vmax=-55,rasterized=True)
            ax.set(xlim=(0,len(pcm)/SR),ylim=(low/1000,high/1000),xlabel='Clip time (s)',ylabel='Frequency (kHz)')
            if not continuous: ax.axvline(((a+z)/2)-start/SR,color='cyan',alpha=.75,linewidth=.8)
        fig.savefig(out/'images'/f'{ident}.png',dpi=95); plt.close(fig)
        lineage=[GROUPS[group]] if category in ('control','continuous') else list(GROUPS)
        key[ident]={'unique_id':f'U{idx+1:03d}','recording':f.key,'group':GROUPS[group],'clip_start_sample':start,'clip_end_sample':stop,'sample_rate':SR,'category':category,'acquisition_groups':lineage,'source':detail,'box':b[:4]}
        public.append({'item_id':ident,'duration_s':len(pcm)/SR,'continuous':continuous,'zoom_low_hz':max(0,lo-1500),'zoom_high_hz':min(upper,hi+1500)})
    dump(out/'items.json',public); dump(private/'key.json',{'seed':args.seed,'items':key,'repeat_unique_ids':[f'U{i+1:03d}' for i in repeats]})
    dump(private/'manifest.json',{'seed':args.seed,'counts':dict(Counter(x[3] for x in selected)),'items':len(order),'acquisition':'held fold base CNN; trained on other three groups, plus item source group','sampling':'purposive controls, upper tail and similarity; uniform within a randomly subsampled unmatched candidate pool, not all proposal IDs; windows uniform over legal start samples','source_model_sha256':{GROUPS[g]:sha(OLD/'artifacts'/'april'/'mining'/f'fold{g+1}'/'base.pt') for g in range(4)}})
    print(f'Public: {out}/index.html; private: {private}/key.json')

def validate_response(resp,key):
    if not isinstance(resp,dict) or set(resp)-set(key): raise ValueError('unknown item ID or invalid response object')
    result=[]
    for ident,r in resp.items():
        k=key[ident]; duration=(k['clip_end_sample']-k['clip_start_sample'])/SR
        if not isinstance(r,dict): raise ValueError(f'{ident}: invalid response')
        annotations=r.get('annotations',[])
        if not isinstance(annotations,list): raise ValueError(f'{ident}: annotations must be a list')
        converted=[]
        for ann in annotations:
            classes=ann.get('classes',[]); a=float(ann['start_s']); b=float(ann['end_s']); lo=float(ann['low_hz']); hi=float(ann['high_hz'])
            if not classes or len(set(classes))!=len(classes) or not set(classes)<=CLASSES: raise ValueError(f'{ident}: invalid classes')
            if not all(map(math.isfinite,[a,b,lo,hi])) or not (0<=a<b<=duration and 0<=lo<hi<=SR/2): raise ValueError(f'{ident}: invalid interval or band')
            if ann.get('confidence') not in ('low','medium','high') or ann.get('visibility') not in ('clear','partial','not visible'): raise ValueError(f'{ident}: invalid confidence or visibility')
            start=k['clip_start_sample']+round(a*SR); end=k['clip_start_sample']+round(b*SR)
            if not start<end: raise ValueError(f'{ident}: interval rounds to zero samples')
            points=[]
            for p in ann.get('points',[]):
                t=float(p['time_s']); hz=float(p['frequency_hz']); seg=p['segment']
                if not isinstance(seg,int) or seg<0 or not all(map(math.isfinite,[t,hz])) or not (a<=t<=b and lo<=hz<=hi): raise ValueError(f'{ident}: point outside annotated region')
                points.append({'sample':k['clip_start_sample']+round(t*SR),'frequency_hz':hz,'segment':seg})
            converted.append({'start_sample':start,'end_sample':end,'low_hz':lo,'high_hz':hi,'classes':classes,'confidence':ann['confidence'],'visibility':ann['visibility'],'points':points})
        result.append({'item_id':ident,'unique_id':k['unique_id'],'recording':k['recording'],'group':k['group'],'reviewed_start_sample':k['clip_start_sample'],'reviewed_end_sample':k['clip_end_sample'],'sample_rate':SR,'acquisition_groups':k['acquisition_groups'],'annotations':converted,'notes':str(r.get('notes',''))})
    return result

def main():
    p=argparse.ArgumentParser(); sub=p.add_subparsers(dest='cmd',required=True)
    b=sub.add_parser('build'); b.add_argument('--seed',type=int,default=6041203); b.add_argument('--output',default=REVIEW/'public'); b.add_argument('--private',default=REVIEW/'private')
    i=sub.add_parser('import'); i.add_argument('--responses',required=True); i.add_argument('--key',default=REVIEW/'private'/'key.json'); i.add_argument('--output',required=True); i.add_argument('--points',help='Optional CSV: item_id,segment,time_s,frequency_hz')
    s=sub.add_parser('split'); s.add_argument('--overlay',required=True); s.add_argument('--fit-groups',required=True); s.add_argument('--excluded-groups',required=True); s.add_argument('--output',required=True)
    a=sub.add_parser('agreement'); a.add_argument('--overlay',required=True); a.add_argument('--output',required=True)
    args=p.parse_args()
    if args.cmd=='build': build(args); return
    if args.cmd=='import':
        k=json.loads(Path(args.key).read_text()); raw=json.loads(Path(args.responses).read_text())
        if args.points:
            with open(args.points, newline='', encoding='utf-8-sig') as stream:
                reader=csv.DictReader(stream)
                if reader.fieldnames != ['item_id','segment','time_s','frequency_hz']: raise ValueError('points CSV header must be item_id,segment,time_s,frequency_hz')
                for row in reader:
                    ident=row['item_id']; seg=int(row['segment']); t=float(row['time_s']); hz=float(row['frequency_hz'])
                    if ident not in raw: raise ValueError(f'{ident}: point has no response')
                    matches=[a for a in raw[ident].get('annotations',[]) if float(a['start_s'])<=t<=float(a['end_s']) and float(a['low_hz'])<=hz<=float(a['high_hz'])]
                    if len(matches)!=1: raise ValueError(f'{ident}: point must lie in exactly one annotated region')
                    matches[0].setdefault('points',[]).append({'segment':seg,'time_s':t,'frequency_hz':hz})
        result=validate_response(raw,k['items']); dump(args.output,{'schema':'dugong-review-overlay-v1','items':result}); return
    overlay=json.loads(Path(args.overlay).read_text()); items=overlay['items']
    if overlay.get('schema')!='dugong-review-overlay-v1': raise ValueError('unexpected overlay schema')
    if args.cmd=='split':
        fit=set(args.fit_groups.split(',')); excluded=set(args.excluded_groups.split(','))
        if not fit or not excluded or not fit<=set(GROUPS) or not excluded<=set(GROUPS) or fit&excluded or fit|excluded!=set(GROUPS): raise ValueError('fit and excluded must partition A,B,C,D')
        eligible=[x for x in items if x['group'] in fit and set(x['acquisition_groups'])<=fit and not (set(x['acquisition_groups'])&excluded)]
        # A repeat is an independent reliability observation, not another training example.
        unique = {}
        for x in sorted(eligible, key=lambda v: v['item_id']): unique.setdefault(x['unique_id'], x)
        dump(args.output,{'schema':overlay['schema'],'fit_groups':sorted(fit),'excluded_groups':sorted(excluded),'items':list(unique.values()),'excluded_count':len(items)-len(eligible),'repeat_observations_omitted':len(eligible)-len(unique)}); return
    by={}
    for x in items: by.setdefault(x['unique_id'],[]).append(x)
    pairs=[]
    for uid,xs in sorted(by.items()):
        if len(xs)!=2: continue
        cats=[sorted({c for a in x['annotations'] for c in a['classes']}) for x in xs]
        pairs.append({'unique_id':uid,'item_ids':[x['item_id'] for x in xs],'classes':cats,'exact_class_set_agreement':cats[0]==cats[1], 'annotation_counts':[len(x['annotations']) for x in xs]})
    dump(args.output,{'completed_repeat_pairs':len(pairs),'exact_class_set_agreements':sum(x['exact_class_set_agreement'] for x in pairs),'pairs':pairs,'interpretation':'Descriptive within-reviewer repeat agreement only; inspect individual disagreements. Missing responses are not negatives.'})
if __name__=='__main__': main()
