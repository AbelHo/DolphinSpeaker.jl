"""The rule on camera sound where no tone can be.  usage: null.py   (writes null/*.pkl; summarise with nullsum.py)

Each trial is one +-30 s matched-filter search, as the sync does it, at a tone frequency (3000, 2000 Hz) or beside it,
with the moments of the real sync signal (DC pulse and both bursts, offsets -3 .. +1 s) cut out of the searched range."""
import pickle, os
from det import *


def trials(h5):
    x, t, _ = camaudio(h5[:-3] + '.mka')
    v = ss.resample_poly(x, 5, 2); vt = np.interp(np.arange(len(v)) * 0.4, np.arange(len(t)), t)
    dur = vt[-1]; out = []
    with h5py.File(h5) as h:
        e = clean_rec(h['end'][3].astype(float)); e0 = h.attrs['end_t0']; total = h.attrs['duration_s']
    env = np.abs(ss.hilbert(bp(e, 2000, 20))); env[:2 * FS] = 0; env[-FS:] = 0
    signals = (2.4, total - 26.5, e0 + np.argmax(env) / FS)      # start burst, end burst (nominal and found)

    def one(fc, c, region):
        a = np.searchsorted(vt, c - 31); z = np.searchsorted(vt, c + 31)
        if z - a < 10 * FS:
            return
        tm = template(0.25, fc, FS); m = len(tm)
        cc = np.abs(corr_valid(bp(v[a:z], fc), tm))
        tt = vt[a:a + len(cc)] + m / 2 / FS
        keep = np.abs(tt - c) <= 30
        for s in signals:
            keep &= ~((tt > s - 3.5) & (tt < s + 1.5))
        cc = cc[keep]; tt = tt[keep]
        if len(cc) < FS:
            return
        k = int(np.argmax(cc)); far = np.abs(tt - tt[k]) > .2
        out.append(dict(fc=fc, c=c, region=region, lag=float(tt[k] - c), snr=float(cc[k] / np.median(cc)), ratio=float(cc[k] / cc[far].max())))

    for fc in (3000, 2000, 2750, 2250, 3250, 1750):
        one(fc, 2.4, 'start'); one(fc, dur - 26.5, 'end')
        for c in (75, 140, 205, 270):
            if c + 32 < dur - 35:
                one(fc, c, 'middle')
    return out


if __name__ == "__main__":
    os.makedirs('null', exist_ok=True)
    for h5 in sorted(glob.glob(f'{C}/*/*.h5')):
        sid = h5.split('/')[-2]; p = f'null/{sid}__{os.path.basename(h5)[:-3]}.pkl'
        if os.path.exists(p) or sid == '2021-05-20b':      # a second copy of 2021-05-20
            continue
        pickle.dump(trials(h5), open(p, 'wb'))
