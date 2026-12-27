"""Regression tests for signal assumptions, trigger rules and reproducibility boundaries."""

import csv
from itertools import product
from pathlib import Path
import tempfile
import unittest
import numpy as np

from corpus import ART, OLD, OUT, POOLS, SUM, ROLES, SR, Corpus, load, read, sha
from fit_families import marks, positive_mass
from band_options import plan
from choices import distribute
from corroborate import pairs
from persistent import optimize, evidence, spans
from forecast import predict
from interior import score, signs, GUARD
from tracks import read_table


class Check(unittest.TestCase):
    def test_interval_dp_matches_exhaustive(self):
        rng = np.random.default_rng(49)
        for n in range(1, 10):
            for minimum in (1, 2, 3, 5):
                x = rng.uniform(-2, 3, n)
                p = 0.7
                best = 0.0
                for use in product((False, True), repeat=n):
                    on = np.flatnonzero(np.diff([False, *use, False])).reshape(-1, 2)
                    if any(b - a < minimum for a, b in on):
                        continue
                    best = max(best, x[list(use)].sum() - p * len(on))
                got = optimize(x, minimum, p)
                self.assertTrue(all(b - a >= minimum for a, b in got))
                self.assertAlmostEqual(sum(x[a:b].sum() - p for a, b in got), best)

    def test_conflict_schedule(self):
        rng = np.random.default_rng(213)
        for n in range(1, 10):
            a = rng.integers(0, 15, n)
            b = a + rng.integers(1, 5, n)
            order = np.argsort(b)
            a, b = a[order], b[order]
            mass = rng.random(n)
            for cost in (0.0, 0.4, 1.0):
                v = plan(mass, a, b, cost)
                self.assertTrue(v)
                self.assertTrue(all(b[i] <= a[j] for i, j in zip(v, v[1:])))
                best = -np.inf
                for use in product((False, True), repeat=n):
                    ids = np.flatnonzero(use)
                    if len(ids) and np.all(b[ids[:-1]] <= a[ids[1:]]):
                        best = max(best, (mass[ids] - cost).sum())
                self.assertAlmostEqual((mass[v] - cost).sum(), best)

    def test_caps_persistence_and_fade(self):
        dt = 256 / SR
        weak = np.full(200, -20.0)
        weak[80:82] = 200.0
        self.assertEqual(optimize(evidence(weak, dt), 12), [])
        strong = np.full(200, 20.0)
        self.assertEqual(optimize(evidence(strong, dt), 12), [(0, 200)])
        strong[70:120] = -10.0
        active = optimize(evidence(strong, dt), 12)
        self.assertEqual(active, [(0, 70), (120, 200)])
        for mode in ("islands", "uniform", "mirror", "partition"):
            x = spans(200, dt, mode, active, [95])
            self.assertEqual(len(x), 2)
            self.assertLessEqual(x[0][1], x[1][0])

    def test_fit_group_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "fit.tsv"
            with (OLD / "references.tsv").open() as f:
                d = csv.DictReader(f, delimiter="\t")
                rows = list(d)
                first = d.fieldnames
            for held, (fit, cal) in ROLES.items():
                self.assertFalse({held, cal} & set(fit))
                with p.open("w") as f:
                    w = csv.DictWriter(f, first, delimiter="\t")
                    w.writeheader()
                    w.writerows(
                        r if r["group"] in fit else {"group": r["group"], "low": "poison"} for r in rows
                    )
                self.assertEqual(list(marks(fit)), list(marks(fit, p)))

    def test_one_report_one_weight(self):
        lots = np.r_[np.zeros(9, int), 1, 2]
        w = positive_mass(lots, np.r_[np.ones(10), 0])
        self.assertEqual(w[-1], 0.0)
        self.assertAlmostEqual(w[:-2].sum() / w[-2], 3.0)
        self.assertAlmostEqual(w.sum(), 40.0)

    def test_calibration_is_not_a_held_quota(self):
        # A tie runs across the nominal rate. Numerical cuts exclude the whole tied block.
        group = np.repeat(list("ABCD"), 1000)
        test = np.zeros(len(group))
        test[group == "A"] = 2
        cal = np.ones(len(group))
        no = np.zeros(len(group), bool)
        chosen, _, _ = distribute(group, (test, cal), (no, no), [10])
        self.assertEqual(chosen["cut10"].sum(), 1000)
        self.assertEqual(chosen["size10"].sum(), 1232)

    def test_archive_integrity_and_masks(self):
        for name, digest in read(OUT / "selection.json")["outputs"].items():
            self.assertEqual(sha(OUT / name), digest)
        for p in POOLS:
            c = Corpus(p, with_physical=False)
            z = load(OUT / p / "masks.npz")
            for name in ("peak", "R28"):
                self.assertTrue(np.array_equal(z["old__" + name][c.t.lead], c.old_mask[name][c.t.lead]))
            active = c.t.member == 0
            i, j, delay = pairs(c, active, c.r28, c.mid)
            self.assertTrue(np.all(i != j))
            self.assertTrue(np.all(delay >= 0.06))
            self.assertTrue(np.all(c.t.file[i] == c.t.file[j]))
            self.assertTrue(np.all(delay >= (c.duration[i] + c.duration[j]) * 0.5))

    def test_prediction_hides_central_pcm(self):
        wave = np.random.default_rng(73).normal(size=10 * SR)
        i = 5 * SR
        j = i + SR // 10
        p = predict(wave, i, j, 3000)
        wave[i:j] = np.nan
        q = predict(wave, i, j, 3000)
        for a, b in zip(p, q):
            np.testing.assert_array_equal(a, b)
            self.assertTrue(np.isfinite(a).all())

    def test_carrier_and_sign(self):
        rng = np.random.default_rng(554)
        t = np.arange(8000) / SR
        x = np.sin(2 * np.pi * (3000 * t + 70 * t * t))
        stack = np.r_[x[None, :], rng.normal(size=(20, len(x)))]
        self.assertEqual(score(stack, 3000)[:, 0].argmax(), 0)
        np.testing.assert_array_equal(abs(stack), abs(signs(stack, rng)))

    def test_interior_controls(self):
        raw = load(ART / "natural.npz")
        full = load(ART / "forecast_natural.npz")
        for ids, clips in zip(raw["ids"], raw["locations"]):
            f, i, j, mid, gap, n, size, hz = ids
            left = full["ids"][:, 0] == i
            right = full["ids"][:, 1] == j
            idx = np.flatnonzero(left & right)
            self.assertEqual(len(idx), 1)
            q = idx[0]
            self.assertTrue(np.array_equal(clips[0, 2:], full["starts"][q] + GUARD))
            for start, width, *other in clips:
                self.assertTrue(np.all(np.diff(other) >= width))
                self.assertTrue(
                    np.all((np.asarray(other) + width <= mid - 5 * SR) | (np.asarray(other) >= mid + 5 * SR))
                )
        a = load(ART / "forecast_synthetic.npz")["raw"]
        np.testing.assert_array_equal(a[:, 1, 2], a[:, 1, 4])

    def test_legacy_partition_controls(self):
        for p in POOLS:
            t = Corpus(p, with_physical=False).t
            active = load(OLD / "routing" / p / "predictions.npz", ["R_28"])["R_28"]
            data = load(ART / p / "regions" / "outputs.npz")
            for k, mode in (("conservative", "trough"), ("equal_conservative", "trough_equal")):
                z = load(OLD / "partition" / p / (k + ".npz"))
                v = data["switch28__" + mode]
                sel = active[z["owner"]]
                np.testing.assert_array_equal(z["ab"][sel], v[:, 5:7])
                np.testing.assert_array_equal(t.lead[z["owner"][sel]], v[:, 0])
                np.testing.assert_allclose(z["boxes"][sel, :2] * SR, v[:, 1:3], rtol=0, atol=1e-6)

    def test_gates_and_units(self):
        d = read(SUM / "decision.json")
        self.assertFalse(d["learned_interval_model"])
        self.assertFalse(d["independent_field_precision_measured"])
        for study in ("allocation", "neighbors", "ranked"):
            self.assertEqual(d["tests"][study]["opportunity_margin"], [])
        self.assertEqual(len(d["tests"]["paired"]["opportunity_margin"]), 1)
        for row in read_table(SUM / "actual.tsv"):
            if row["policy"] == "combine":
                self.assertEqual(int(row["joint_t"]), 207)
                self.assertEqual(int(row["joint_c"]), 762)
                self.assertLessEqual(int(row["intervals"]), 3450)


if __name__ == "__main__":
    unittest.main(verbosity=2)
