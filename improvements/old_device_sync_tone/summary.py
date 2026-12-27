"""Tables for the report.  usage: summary.py cur.json new.json   (the run.jl outputs of the current and the patched code)

Per session: how many recordings each version syncs, burst SNR and peak ratio, offsets, drift, and the camera burst level.
Then the checks behind the report: unchanged results, end-only timing error, drift scatter and offset spread."""
import json, sys, glob, pickle, os
import numpy as np

cur, new = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
cs, ns = (json.load(open(p.replace('.json', '_sessions.json'))) for p in sys.argv[1:3])
R = {f"{o['sid']}/{o['stem']}": o for o in (pickle.load(open(p, 'rb')) for p in glob.glob('res/*.pkl'))}


def fin(v):
    return v is not None and np.isfinite(v)


def rng(a, fmt):
    a = [x for x in a if fin(x)]
    return '-' if not a else (fmt % min(a) if len(a) == 1 else (fmt + ' … ' + fmt) % (min(a), max(a)))


print('| session | rec. | syncs now → patched | start SNR / ratio (median) | end SNR / ratio (median) | offset s | drift ppm | tone in camera |')
print('|---|---|---|---|---|---|---|---|')
for sid in sorted({k.split('/')[0] for k in new}):
    keys = sorted(k for k in new if k.startswith(sid + '/') and R.get(k, {}).get('dur', 0) > 100)
    short = sum(1 for k in new if k.startswith(sid + '/')) - len(keys)
    a = sum(cur[k]['status'] == 'valid' for k in keys); b = sum(new[k]['status'] == 'valid' for k in keys)
    cells = []
    for part in ('start', 'end'):
        v = [R[k][part]['current'] for k in keys if 'current' in R[k].get(part, {})]
        cells.append('-' if not v else f"{np.median([x['snr'] for x in v]):.1f} / {np.median([x['ratio'] for x in v]):.1f}")
    off, drift = [], []
    for k in keys:
        t = new[k].get('tone', {})
        if new[k]['status'] != 'valid':
            continue
        s, e = t.get('start', {}), t.get('end_tone', {})
        off.append(s['offset_s'] if 'offset_s' in s and 'error' not in s else e.get('offset_s'))
        if 'drift_ppm_from_tones' in e:
            drift.append(e['drift_ppm_from_tones'])
    word = 'present' if a == len(keys) else 'faint' if b else 'absent'
    print(f"| {sid} | {len(keys)}{f' (+{short} short)' if short else ''} | {a} → {b} | {cells[0]} | {cells[1]} | {rng(off, '%.2f')} | {rng(drift, '%.0f')} | {word} |")

print('\nRecordings valid now whose result changes with the patch:')
changed = [k for k in cur if cur[k]['status'] == 'valid' and any(cur[k].get(f) != new[k].get(f) for f in ('status', 'offset_s', 'scale', 'n_anchors'))]
print(' ', changed or 'none', f"(of {sum(v['status'] == 'valid' for v in cur.values())} valid)")
for sid, s in cs.items():
    if s['status'] == 'valid':
        x, y = s['pieces'], ns[sid]['pieces']
        same = all(p.get('offset_s') == q.get('offset_s') and p.get('scale') == q.get('scale') for p, q in zip(x, y))
        print(f'  session {sid}: valid now, patched identical: {same}')

# end burst alone: how far off is the offset at the start burst, on recordings where both strict bursts give the truth
both = {k: v for k, v in cur.items() if v.get('status') == 'valid' and v.get('n_anchors') == 2}
e0, e1, dr = [], [], {}
for k, v in both.items():
    t = v['tone']; dr.setdefault(k.split('/')[0], {})[k] = t['end_tone']['drift_ppm_from_tones']
for k, v in both.items():
    t = v['tone']; dt = t['end_tone']['t_recorder_s'] - t['start']['t_recorder_s']
    true, end = t['start']['offset_s'], t['end_tone']['offset_s']
    e0.append(abs(end - true) * 1000)
    others = [d for j, d in dr[k.split('/')[0]].items() if j != k]
    if others:
        e1.append(abs(end - np.mean(others) * 1e-6 * dt - true) * 1000)
for name, e in (('drift unknown (prior 0)', e0), ("drift from the session's other recordings", e1)):
    print(f'end burst only, {name}: n={len(e)} median {np.median(e):.1f} ms, max {max(e):.1f} ms')
d = [x for v in dr.values() for x in v.values()]
print(f'drift over {len(d)} recordings with two strict bursts: median {np.median(d):.0f} ppm, range {min(d):.0f} … {max(d):.0f}')
print('offset spread inside one session (max - min, s):', {s: round(float(np.ptp([v['tone']['start']['offset_s'] for k, v in both.items() if k.startswith(s + '/')])), 2)
      for s in dr if len(dr[s]) > 1})

# the recorder's own burst amplitude (V): a weak or noisy sync output shows here
import h5py
C = os.environ.get('OLDSYNC_CACHE', 'cache')
print('\nrecorder channel 4 start-burst amplitude in V, median per session:')
for sid in sorted({k.split('/')[0] for k in R}):
    amp = []
    for o in R.values():
        if o['sid'] != sid or not o['start']['burst']['valid']:
            continue
        with h5py.File(f"{C}/{sid}/{o['stem']}.h5") as h:
            x = h['start'][3].astype(float)
        b = o['start']['burst']
        i = int(b['t0'] * 20000); n = int(0.05 * 20000); seg = x[i - n // 2:i + n // 2]
        w = 2 * np.pi * b['f0'] * np.arange(len(seg)) / 20000
        amp.append(np.hypot(*np.linalg.lstsq(np.c_[np.cos(w), np.sin(w), np.ones_like(w)], seg, rcond=None)[0][:2]))
    print(f'  {sid}: {np.median(amp):.3f}' if amp else f'  {sid}: not found')
