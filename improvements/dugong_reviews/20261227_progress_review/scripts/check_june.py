"""The June exam counted again from the raw Raven table, with a control for chance and the spread over recordings."""
from common import *

d, refs = june(), marks("june")
rows = np.flatnonzero(d["score"] >= d["cut"])
ev = [d["ev"][i] for i in rows]
spans, one = [(e["start"], e["end"]) for e in ev], [[i] for i in range(len(ev))]
n = {k: sum(r[4] == k for v in refs.values() for r in v) for k in KINDS}
m, f, missed = count(refs, d["rec"][rows], spans, one, ev)
print(f"{len(rows)} detections, marks {n}\nmatched one to one {m}, found {f}")
everything = count(refs, d["rec"], list(zip(d["start"], d["end"])), [[i] for i in range(len(d["ev"]))], d["ev"])
print("found among everything heard, before ranking:", everything[1])
for s in (-47, -13, 17, 61, 131):
    a, b, _ = count(refs, d["rec"][rows], spans, one, ev, shift=s)
    print(f"   marks moved by {s:+4d} s: found {b} (what chance and dense runs would give)")

lost, out = {(k, r[0]) for k, r in missed}, []
for k, v in sorted(refs.items()):
    c = {q: [r for r in v if r[4] == q] for q in KINDS}
    out.append(dict(recording=k, **{f"{q}s": len(c[q]) for q in KINDS}, **{f"{q}s_found": sum((k, r[0]) not in lost for r in c[q]) for q in KINDS}))
save("june_by_recording.tsv", out)
a = np.array([[r["chirps"], r["chirps_found"], r["trills"], r["trills_found"]] for r in out])
rng = np.random.default_rng(1)
b = np.array([a[rng.integers(0, len(a), len(a))].sum(0) for _ in range(20000)])
b = b[(b[:, 0] > 0) & (b[:, 2] > 0)]
for name, x in (("chirps", b[:, 1] / b[:, 0]), ("trills", b[:, 3] / b[:, 2])):
    print(f"{name} found, 90% interval when the {len(a)} recordings are resampled: {np.percentile(x, 5):.1%} to {np.percentile(x, 95):.1%}")
