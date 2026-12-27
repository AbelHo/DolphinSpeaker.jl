"""How faint would a sync signal have to be to go unnoticed?  usage: inj.py SESSION:INDEX [...]

Searches the whole file (any lag) for both bursts and the DC pulse, then adds an ideal copy of the recorder's signal
(2 V pulse, 0.3 V bursts, scaled by `gain`) to the hum-free camera sound 0.4 s early and searches +-30 s again."""
from det import *
from pulse import SOS, ideal_pulse, PULSE_LEAD, PULSE_W
import sys


def run(sid, k):
    h5 = sorted(glob.glob(f'{C}/{sid}/*.h5'))[k]
    with h5py.File(h5) as h:
        rs = clean_rec(h['start'][3].astype(float)); re_ = clean_rec(h['end'][3].astype(float)); e0 = h.attrs['end_t0']
    x, t, _ = camaudio(h5[:-3] + '.mka'); y, _ = dehum(x)
    bs = find_burst(rs[:30 * FS], 0.0, 3000); be = find_burst(re_, e0, 2000)

    def curves(y):
        out = []
        for b in (bs, be):
            tm = template(b['T'], b['f0'], 8000); out.append(score_lags(y, t, (tm, len(tm) / 2, b['t0']), None, 400.0))
        out.append(score_lags(ss.sosfiltfilt(SOS, y), t, (ideal_pulse(), 160, bs['t0'] - PULSE_LEAD), None, 400.0))
        return out

    print(sid, os.path.basename(h5)[:-3])
    for n, (l, z) in zip(('start burst', 'end burst', 'pulse'), curves(y)):
        b = best(l, z); print(f'   whole file, {n}: lag {b["lag"]:+.2f} s, z {b["z"]:.1f}, peak ratio {b["ratio"]:.2f}')
    for g in (0.1, 0.03, 0.01, 0.003):
        z_ = y.copy()
        for b, lead, w, volts in ((bs, 0, 0.25, 0.3), (be, 0, 0.25, 0.3), (bs, PULSE_LEAD, PULSE_W, 2.0)):
            start = b['t0'] - (lead if lead else w / 2) - 0.4
            n = int(w * 8000); i = np.searchsorted(t, start)
            s = np.ones(n) if volts == 2.0 else np.real(template(w, b['f0'], 8000))
            z_[i:i + n] += g * volts * s[:len(z_[i:i + n])]
        res = []
        for n, (l, z) in zip(('start', 'end', 'pulse'), curves(z_)):
            m = np.abs(l) <= 30; b = best(l[m], z[m]); res.append(f'{n} err {1000 * (b["lag"] + 0.4):+.0f} ms z {b["z"]:.1f} ratio {b["ratio"]:.2f}')
        print(f'   gain {g}: burst peak {g * 0.3:.4f} of full scale | ' + ' | '.join(res))


for a in sys.argv[1:]:
    sid, k = a.split(':'); run(sid, int(k))
