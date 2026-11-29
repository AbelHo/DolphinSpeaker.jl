import csv, json, math, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
B = 'calibration_runs/clicker_20261125/constrained_v2_gated_r2'
OUT = sys.argv[1]
BLUE, ORANGE, INK, INK2, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False})
modes = [('Off', 'Off'), ('On', 'HS EIS (On)'), ('Boost', 'HS Boost')]
def f(x):
    try:
        v = float(x); return v if math.isfinite(v) else None
    except ValueError:
        return None
def clip_end(x0, y0, x1, y1, xmin, xmax, ymin, ymax):
    """End point of the segment (x0,y0)->(x1,y1) clipped to the box; cut=True when it was shortened."""
    t = 1.0
    for d, lo, hi, o in ((x1 - x0, xmin, xmax, x0), (y1 - y0, ymin, ymax, y0)):
        if d > 0: t = min(t, (hi - o) / d)
        elif d < 0: t = min(t, (lo - o) / d)
    t = max(t, 0.0)
    return x0 + t * (x1 - x0), y0 + t * (y1 - y0), t < 1.0
# --- Figure 1: error distributions
fig, axes = plt.subplots(3, 2, figsize=(9.5, 9), sharex=True, sharey=True)
for i, (m, label) in enumerate(modes):
    for j, r in enumerate(('A', 'B')):
        ax = axes[i, j]
        rows = list(csv.DictReader(open(f'{B}/{m}/{r}/predictions.csv')))
        v = np.sort([x for x in (f(q['v2_deploy_angle_deg']) for q in rows) if x is not None])
        b = np.sort([x for x in (f(q['d3_baseline_angle_deg']) for q in rows) if x is not None])
        vh = [x for x in (f(q['v2_deploy_angle_deg']) for q in rows if q['split'] == 'heldout') if x is not None]
        bh = [x for x in (f(q['d3_baseline_angle_deg']) for q in rows if q['split'] == 'heldout') if x is not None]
        ax.step(v, np.arange(1, len(v) + 1) / len(v), where='post', color=BLUE, lw=2, label='v2 calibrated')
        ax.step(b, np.arange(1, len(b) + 1) / len(b), where='post', color=ORANGE, lw=2, label='uncalibrated baseline')
        ax.axvline(5, color=GRID, lw=1, zorder=0)
        ax.grid(axis='both', color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.set_xlim(0, 15); ax.set_ylim(0, 1.02)
        status = 'fitted' if r == 'A' else 'provisional (A lens shape)'
        ax.set_title(f'{label}, rig {r}: {status}', loc='left', color=INK, fontsize=10)
        txt = (f'all clean clicks: v2 {np.median(v):.2f}°, base {np.median(b):.2f}° (n={len(v)})\n'
               f'held-out only: v2 {np.median(vh):.2f}°, base {np.median(bh):.2f}° (n={len(vh)})')
        ax.text(14.6, 0.04, txt, ha='right', va='bottom', fontsize=8, color=INK2)
        if i == 2: ax.set_xlabel('angular error to the marked clicker (deg)')
        if j == 0: ax.set_ylabel('fraction of clicks ≤ error')
axes[0, 0].legend(loc='center right', frameon=False, fontsize=8)
fig.suptitle('Clicker session 2026-11-25: error after the acoustic gate (heard by both rigs, GCC closure < 0.5 sample)',
             x=0.01, ha='left', color=INK, fontsize=11)
fig.text(0.01, 0.005, 'Gate chosen after seeing errors (optimistic). "All clean" includes the clicks used for fitting; held-out is the honest test.\n'
         'Off held-out is dominated by one acoustic-anomaly window (block 19, ~40° off for both v2 and baseline).',
         fontsize=8, color=INK2, va='bottom')
fig.tight_layout(rect=(0, 0.04, 1, 0.97)); fig.savefig(f'{OUT}/results_error_cdf.png', dpi=130); plt.close(fig)
# --- Figure 2: where the clicks are in the frame, and the residual arrows
fig, axes = plt.subplots(3, 2, figsize=(10, 8.6))
for i, (m, label) in enumerate(modes):
    for j, r in enumerate(('A', 'B')):
        ax = axes[i, j]
        cal = json.load(open(f'{B}/{m}/{r}/calibration_v2.json'))
        W, H = cal['width'], cal['height']
        rows = list(csv.DictReader(open(f'{B}/{m}/{r}/predictions.csv')))
        ax.add_patch(plt.Rectangle((0, 0), W, H, fill=False, ec=INK2, lw=1))
        if 'image_circle' in cal:
            c = cal['image_circle']; ax.add_patch(plt.Circle((c['cx'], c['cy']), c['r'], fill=False, ec=GRID, lw=1, ls='--'))
        for q in rows:
            ax_, ay, px, py = (f(q[k]) for k in ('annotation_x', 'annotation_y', 'v2_deploy_x', 'v2_deploy_y'))
            if None in (ax_, ay): continue
            held = q['split'] == 'heldout'
            if px is not None and py is not None:
                ex, ey, cut = clip_end(ax_, ay, px, py, -150, W + 150, -150, H + 150)
                ax.annotate('', xy=(ex, ey), xytext=(ax_, ay),
                            arrowprops=dict(arrowstyle='-|>', color=BLUE, lw=1.1, mutation_scale=8, shrinkA=0, shrinkB=0,
                                            linestyle='--' if cut else '-'))
            ax.plot(ax_, ay, 'o', ms=4.5 if not held else 6, mfc='white' if held else INK, mec=INK, mew=1)
        for k in (1, 2): ax.axvline(W * k / 3, color=GRID, lw=0.6); ax.axhline(H * k / 3, color=GRID, lw=0.6)
        ax.set_xlim(-150, W + 150); ax.set_ylim(H + 150, -150); ax.set_clip_on(True); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_visible(False)
        ax.set_title(f'{label}, rig {r} ({W}×{H})', loc='left', color=INK, fontsize=10)
fig.suptitle('Marked clicker positions (● train, ○ held-out); blue arrow: marked clicker → v2 prediction (length = error;\ndashed arrow = continues off-panel). Grid = 3×3 coverage regions; dashed grey circle = Off image circle.',
             x=0.01, ha='left', color=INK, fontsize=10.5)
fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig(f'{OUT}/results_frame_coverage.png', dpi=130); plt.close(fig)
print('ok')
