"""False-accept rates from null/*.pkl for the single-burst thresholds."""
import pickle, glob, collections
import numpy as np

T = [dict(o, rec=p) for p in glob.glob('null/*.pkl') for o in pickle.load(open(p, 'rb'))]
print(len(T), 'trials from', len({o['rec'] for o in T}), 'recordings')
s = np.array([o['snr'] for o in T]); r = np.array([o['ratio'] for o in T]); lag = np.array([o['lag'] for o in T])
print('snr 99th/max %.1f %.1f, ratio 99th/max %.2f %.2f' % (np.percentile(s, 99), s.max(), np.percentile(r, 99), r.max()))
for name, m in {'current: snr>=8, ratio>=2.5': (s >= 8) & (r >= 2.5),
                'faint end burst: snr>=4, ratio>=2.5, |offset|<=5 s': (s >= 4) & (r >= 2.5) & (np.abs(lag) <= 5),
                'ratio>=2.5 alone': r >= 2.5, 'ratio>=2.0 alone': r >= 2.0, 'snr>=8 alone': s >= 8, 'snr>=4 alone': s >= 4}.items():
    print(f'  {name:52s} {m.sum():4d} of {len(T)} = {m.mean():.4f}')
# the agreeing start burst: snr>=4 and within 43 ms (130 ppm x 331 s) of where the accepted end burst puts it
print(f'  agreeing start burst by chance: {(s >= 4).mean():.3f} x 0.086 s / 60 s = {(s >= 4).mean() * 0.086 / 60:.5f}')
for o in T:
    if o['snr'] >= 4 and o['ratio'] >= 2.5:
        print('   false:', o['rec'][5:-4], o['region'], o['fc'], 'lag %+.2f snr %.1f ratio %.2f' % (o['lag'], o['snr'], o['ratio']))
