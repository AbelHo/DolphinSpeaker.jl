"""Regression tests for clocks, group capacity, isolation and numerical transfer."""

import itertools
import unittest
import numpy as np

from assign import components, solution
from families import displacement
from tracks import Tracks, FIRST, LENS, HOP, V, read_table
from lab import OUT, POOLS, load, read, sha
from select_rows import addition, anchors, family_scores


class ScientificContract(unittest.TestCase):
    def test_tiny_conflict_systems_against_exhaustive_search(self):
        rng = np.random.default_rng(738)
        for _ in range(65):
            kind = rng.integers(0, 2, 6)
            n = 9
            possible = []
            parents = {}
            for k in range(n):
                start = int(rng.integers(0, 7))
                end = start + int(rng.integers(1, 5))
                r = int(rng.integers(0, len(kind)))
                j = int(rng.integers(0, 3))
                parents.setdefault(j, []).append((start, end, r, k))
                possible.append((j, start, end, r))
            counts = set()
            for mask in range(1 << n):
                keep = [q for i, q in enumerate(possible) if (mask >> i) & 1]
                if len(set(q[3] for q in keep)) != len(keep):
                    continue
                if any(
                    a[0] == b[0] and a[1] < b[2] and b[1] < a[2] for a, b in itertools.combinations(keep, 2)
                ):
                    continue
                tr = sum(kind[q[3]] for q in keep)
                counts.add((len(keep) - tr, tr))
            optimal = {
                (a, b)
                for a, b in counts
                if not any(c >= a and d >= b and (a, b) != (c, d) for c, d in counts)
            }
            actual, _ = solution(components(parents), kind)
            self.assertEqual(set(actual), optimal)

    def test_frozen_line_clocks(self):
        for p in POOLS:
            t = Tracks(p)
            for v, name in enumerate(V):
                line = t.view == v
                self.assertTrue(line.any(), name)
                offset = 0 if v < 3 else (64 if v == 3 else 192)
                samples = t.clock[np.repeat(line, np.diff(t.offset))]
                self.assertTrue(np.all(samples % HOP[v] == offset), name)
            for case in ("shift", "old_shift"):
                dt = displacement(t, case)
                self.assertTrue((t.start + dt >= FIRST[t.file]).all())
                self.assertTrue((t.end + dt <= LENS[t.file]).all())
                self.assertFalse(dt[t.lead].any())

    def test_original_bounds(self):
        got = read_table(OUT / "ceilings.tsv")
        old = read_table(OUT.parent / "baseline/bounds.tsv")
        for row in got:
            if row["case"] != "old" or row["metric"] not in ("joint", "strict") or row["queue"] == "size":
                continue
            q = row["queue"]
            line = "lead" if q.startswith("lead_") else "members"
            base = q.removeprefix("lead_").replace("peak", "score_peak")
            if base not in ("all", "score_peak", "R28"):
                continue
            policy = "joint" if row["metric"] == "joint" else "strict_joint"
            (ref,) = [
                r
                for r in old
                if r["pool"] == row["pool"]
                and r["lines"] == line
                and r["queue"] == base
                and r["metric"] == policy
            ]
            for k in ("any_chirp", "any_trill", "chirp_max", "trill_max", "total_max"):
                self.assertEqual(int(ref[k]), int(row[k]), (row["pool"], base, line, k))

    def test_transfer_has_no_held_threshold_dependency(self):
        for p in POOLS:
            t = Tracks(p)
            d = OUT / p
            families = load(d / "families.npz", ["short"])["short"]
            f = load(d / "frozen_scores.npz")
            held, cal = family_scores(t, families, "S", f)
            pt, _ = anchors(t)
            old, _, before, _ = addition(t, held, cal, pt["peak"], pt["peak_cal"])
            poison = held.copy()
            poison[np.isfinite(poison)] = -1.0e25
            other, _, after, _ = addition(t, poison, cal, pt["peak"], pt["peak_cal"])
            for group, cut in before.items():
                self.assertEqual(cut["cut"], after[group]["cut"])
            self.assertTrue((old != other).any())

    def test_challenge_recounts(self):
        sweeps = read_table(OUT / "sweep_trials.tsv.gz")
        gaps = read_table(OUT / "gap_trials.tsv.gz")
        self.assertEqual(len(sweeps), 57600)
        self.assertEqual(len(gaps), 9600)
        for rows, group, metrics in [
            (sweeps, "duration", ("hit", "joint", "strict")),
            (gaps, "bed", ("either", "both", "split", "located")),
        ]:
            d = {(r["pool"], r["pair"], r["test"], r[group], r["view"]): r for r in rows}
            self.assertEqual(len(d), len(rows))
            for k, v in d.items():
                if k[-1] not in ("short", "long"):
                    continue
                views = ("short256", "short512") if k[-1] == "short" else ("long64", "long192")
                for m in metrics:
                    self.assertEqual(int(v[m]), max(int(d[k[:-1] + (s,)][m]) for s in views))

    def test_no_artificial_fundamentals(self):
        for p in POOLS:
            z = load(OUT / p / "lines.npz")
            y = load(OUT / p / "pieces.npz")
            rng = np.random.default_rng(18)
            for i in rng.choice(len(y["row"]), 2000, replace=False):
                row = y["row"][i]
                left, right = y["first"][i], y["last"][i]
                self.assertLessEqual(z["offset"][row], left)
                self.assertLessEqual(right, z["offset"][row + 1])
                freq = z["freq"][left:right].astype(float)
                pad = max(150.0, 0.08 * np.median(freq))
                self.assertAlmostEqual(y["low"][i], max(0.0, freq.min() - pad))
                self.assertAlmostEqual(y["high"][i], freq.max() + pad)

    def test_masks_no_duplicate_slots(self):
        for p in POOLS:
            root = OUT / p
            q = load(root / "families.npz")
            mask = load(root / "masks.npz")
            concrete = load(root / "concrete.npz")
            for name, value in concrete.items():
                if not name.endswith("__representative") or name.startswith("cost__"):
                    continue
                case = name.split("__")[0]
                group = q[case]
                active = mask[name.removesuffix("__representative")]
                self.assertTrue(active[value].all())
                self.assertTrue(np.array_equal(np.unique(group[active]), np.sort(group[value])))

    def test_immutable_inputs(self):
        for name in ["scan_spec", "physical_scan"]:
            info = read(OUT / f"{name}.json")
            meta = info.get("code", info.get("sources"))
            for file, h in meta.items():
                self.assertEqual(sha(OUT.parent / file), h)
        for name in ["pieces", "evaluated", "selection", "links"]:
            info = read(OUT / f"{name}.json")
            for f, h in info.get("files", info.get("outputs", {})).items():
                self.assertEqual(sha(OUT / f), h)


if __name__ == "__main__":
    unittest.main()
