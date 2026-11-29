#!/usr/bin/env python3
"""Compare saved clock-drift study summaries without reading source media."""
import argparse,csv,json,statistics
from pathlib import Path

def num(row,key):
    try:return float(row[key]) if row.get(key) else None
    except ValueError:return None

def summarize(directory):
    rows=list(csv.DictReader((directory/'recordings.csv').open()))
    fit=[r for r in rows if num(r,'drift_ppm') is not None]
    def vals(key):return [num(r,key) for r in fit if num(r,key) is not None]
    def qpass(r,key):
        v=num(r,key);fps=num(r,'fps');return None if v is None or fps is None else v<250/fps
    drifts=vals('drift_ppm');res=vals('residual_max_us');half=vals('first_half_predict_max_ms')
    qb=[num(r,'quadratic_block_wild_p_bh_q') for r in fit if num(r,'quadratic_block_wild_p_bh_q') is not None]
    qf=[num(r,'quadratic_p_bh_q') for r in fit if num(r,'quadratic_p_bh_q') is not None]
    out={'rows':len(rows),'usable':len(fit),'drift_min_ppm':min(drifts) if drifts else None,'drift_max_ppm':max(drifts) if drifts else None,'drift_median_ppm':statistics.median(drifts) if drifts else None,
         'residual_over_1ms':sum(v>1000 for v in res),'residual_max_ms':max(res)/1000 if res else None,
         'residual_quarter_frame_pass':sum((num(r,'residual_max_frames') or 0)<.25 for r in fit if num(r,'residual_max_frames') is not None),
         'first_half_over_1ms':sum(v>1 for v in half),'first_half_max_ms':max(half) if half else None,
         'first_half_quarter_frame_pass':sum(qpass(r,'first_half_predict_max_ms') is True for r in fit),
         'block_wild_bh_significant':sum(v<.05 for v in qb),'block_wild_bh_tested':len(qb),'f_test_bh_significant':sum(v<.05 for v in qf),
         'above_100ppm':sum(abs(v)>100 for v in drifts),'sibling_candidates':sum(r.get('pairing_rule')=='sibling' for r in rows),
         'sibling_usable':sum(r.get('pairing_rule')=='sibling' for r in fit)}
    return out,rows,fit

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('baseline',type=Path);p.add_argument('same',type=Path);p.add_argument('sibling',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    sources=[('Committed',a.baseline),('Same-folder rerun',a.same),('Sibling rerun',a.sibling)]
    results={};records={}
    for name,path in sources:
        summary,rows,fit=summarize(path);results[name]=summary;records[name]=(rows,fit)
    base=results['Committed'];same=results['Same-folder rerun'];sibling=results['Sibling rerun']
    def signature(v):return (v['residual_over_1ms']==0,v['first_half_over_1ms']==0,v['residual_quarter_frame_pass']==v['usable'],v['first_half_quarter_frame_pass']==v['usable'],v['block_wild_bh_significant']>0,v['above_100ppm']==0)
    new=[r for r in records['Sibling rerun'][1] if r.get('pairing_rule')=='sibling']
    L=['# Clock-drift pairing comparison','','| Metric | Committed | Same-folder rerun | Sibling rerun |','|---|---:|---:|---:|']
    fields=[('Usable recordings','usable'),('Fitted drift minimum (ppm)','drift_min_ppm'),('Fitted drift median (ppm)','drift_median_ppm'),('Fitted drift maximum (ppm)','drift_max_ppm'),('Linear residuals >1 ms','residual_over_1ms'),('Maximum linear residual (ms)','residual_max_ms'),('Linear residuals below 1/4 frame','residual_quarter_frame_pass'),('First-half errors >1 ms','first_half_over_1ms'),('Maximum first-half error (ms)','first_half_max_ms'),('First-half errors below 1/4 frame','first_half_quarter_frame_pass'),('Block-wild BH q<0.05','block_wild_bh_significant'),('Block-wild tests','block_wild_bh_tested'),('Nested F-test BH q<0.05','f_test_bh_significant'),('Fitted |drift| >100 ppm','above_100ppm'),('Usable sibling pairs','sibling_usable')]
    for label,key in fields:
        def f(v):return '—' if v is None else f'{v:.3f}' if isinstance(v,float) else str(v)
        L.append('| '+label+' | '+' | '.join(f(results[name][key]) for name,_ in sources)+' |')
    L+=['',f"Sibling selection contributed {sibling['sibling_candidates']} candidate recordings and {sibling['sibling_usable']} usable recordings. Relative to the {same['usable']} usable same-folder recordings, that changes the usable sample size by {sibling['usable']-same['usable']}."]
    gain=sibling['usable']-same['usable']
    if gain==0:L+=['There is no usable sampling gain, so this does not make the study more reliable.']
    elif gain==1:L+=['One additional usable recording is a modest sampling gain, not a much more reliable study: recordings are clustered by device and day, and the extra session does not establish performance in unobserved conditions.']
    else:L+=['The gain must be interpreted in light of device/day clustering and the coverage of the added sessions; raw recording count alone does not establish reliability.']
    L+=['The broad tolerance and drift-bound conclusions are unchanged across the three result sets.' if signature(base)==signature(same)==signature(sibling) else 'At least one broad tolerance or drift-bound result differs across the result sets; inspect the table before applying the original conclusion.']
    for row in new:
        L+=['',f"Sibling-paired recording `{row['recording_id']}`: drift {float(row['drift_ppm']):.3f} ppm, maximum linear residual {float(row['residual_max_us'])/1000:.3f} ms, maximum first-half prediction error {float(row['first_half_predict_max_ms']):.3f} ms; camera `{row.get('camera_serial') or 'unknown'}`."]
    pair_deltas=[]
    for left,right in (('Committed','Same-folder rerun'),('Same-folder rerun','Sibling rerun')):
        x={(r['folder'],r['recording_id']):r for r in records[left][1]};y={(r['folder'],r['recording_id']):r for r in records[right][1]};common=sorted(x.keys() & y.keys())
        for key in common:
            row={'comparison':left+' vs '+right,'folder':key[0],'recording_id':key[1]}
            for col in ('drift_ppm','residual_max_us','first_half_predict_max_ms'):
                a1=num(x[key],col);b1=num(y[key],col);row[col+'_delta']=None if a1 is None or b1 is None else b1-a1
            pair_deltas.append(row)
        differences=[abs(z['drift_ppm_delta']) for z in pair_deltas if z['comparison']==left+' vs '+right and z['drift_ppm_delta'] is not None]
        L+=['',f'{left} versus {right}: {len(common)} common usable recordings; largest absolute change in fitted drift {max(differences):.6f} ppm.' if differences else f'{left} versus {right}: no common fitted drift values.']
    manifests=[]
    for _,path in sources:
        mp=path/'manifest.json';manifests.append(json.loads(mp.read_text()) if mp.exists() else {})
    h0=manifests[0].get('measurement_code_sha256',{});h1=manifests[1].get('measurement_code_sha256',{});h2=manifests[2].get('measurement_code_sha256',{})
    if h1 and h2:
        L+=['','The two reruns used identical recorded measurement-source hashes.' if h1==h2 else 'The reruns recorded different measurement-source hashes; interpret their comparison cautiously.']
    changed=sorted(n for n in h0.keys()|h1.keys() if h0.get(n)!=h1.get(n))
    if changed:L+=['The committed baseline used different recorded measurement files: '+', '.join(f'`{n}`' for n in changed)+'. The fitted drift values for all common recordings are compared above; source hashes alone do not establish numerical equivalence.']
    L+=['','These are descriptive comparisons of successful waveform matches, not independent clock truth. BH counts can change when the number of tested recordings changes. Failures, rejected candidates, recording identifiers, and report figures are in each run directory.','']
    a.out.mkdir(parents=True,exist_ok=True);(a.out/'comparison.json').write_text(json.dumps(results,indent=2)+'\n');(a.out/'comparison.md').write_text('\n'.join(L))
    if pair_deltas:
        with (a.out/'per_recording_comparison.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(pair_deltas[0]));writer.writeheader();writer.writerows(pair_deltas)
    print('\n'.join(L))
if __name__=='__main__':main()
