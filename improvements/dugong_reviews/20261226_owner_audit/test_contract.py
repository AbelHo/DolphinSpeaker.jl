"""Regression checks for alignment, negative controls and held-data separation."""

from pathlib import Path
import json
import tempfile
import unittest

import numpy as np

from coherence import triple
from highlights import MINIMUM, variants
from oracle import combinations
from support import reachable
from masked import batch, poison_check
from screen import Signals
from shared import OWNER, OUT, POOLS, load, owner, read, table
from transfer import Fold, ROLES
from visibility import visible


class Contract(unittest.TestCase):
    def test_wrong_export_cannot_be_silently_replaced(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "invalid.json"
            for field, value in [("sheet_sha256", "unrelated"), ("ratings", {})]:
                data = read(OWNER)
                data[field] = value
                path.write_text(json.dumps(data))
                with self.assertRaises(ValueError):
                    owner(path)
            for change in ["bad_code", "bad_note", "duplicate", "noncanonical"]:
                d = read(OWNER)
                if change == "bad_code":
                    d["ratings"]["0"]["code"] = "never_seen"
                if change == "bad_note":
                    d["ratings"]["0"]["note"] = 123
                if change == "noncanonical":
                    d["ratings"]["00"] = d["ratings"].pop("0")
                raw = json.dumps(d) if change != "duplicate" else '{"ratings":{}, "ratings":{}}'
                path.write_text(raw)
                with self.assertRaises(ValueError):
                    owner(path)

    def test_score_peak_cuts_do_not_see_held_strengths(self):
        for p in POOLS:
            a = Signals(p)
            b = Signals(POOLS[1] if p == POOLS[0] else POOLS[0])
            for h in ROLES:
                fit = Fold(a, h)
                other = Fold(b, h)
                before, info = fit.threshold(fit.cues(other)["score_peak"])
                old = a.x[fit.test, 11].copy()
                a.x[fit.test, 11] = -10000.0
                after, check = fit.threshold(fit.cues(other)["score_peak"])
                a.x[fit.test, 11] = old
                self.assertEqual(info["first_excluded"], check["first_excluded"])
                np.testing.assert_array_equal(before[fit.cal], after[fit.cal])
                self.assertTrue(np.any(before[fit.test] != after[fit.test]))

    def test_phase_drift(self):
        z = np.arange(120)
        a = triple(0.7 * z + 0.001 * z * z, np.ones(len(z)), 4)
        b = triple(0.001 * z * z, np.ones(len(z)), 4)
        np.testing.assert_allclose(a, b, atol=1e-12)
        self.assertEqual(triple(np.zeros(8), np.ones(8), 4), (0.0, 0.0, 0.0))

    def test_crossing_at_record_border(self):
        for pattern in (
            np.zeros(180),
            np.r_[np.ones(20) * 20, np.zeros(100), np.ones(10) * 15],
            np.full(200, 12.0),
        ):
            parts = variants(pattern[:, None])
            for intervals in parts.values():
                self.assertTrue(all(0 <= i < j <= len(pattern) for i, j in intervals))
                self.assertTrue(all(j <= m for (_, j), (m, _) in zip(intervals, intervals[1:])))
            self.assertTrue(all(j - i >= MINIMUM for i, j in parts["peaks"]))

    def test_gap_and_minimum(self):
        short = np.r_[np.zeros(24), np.full(11, 12.0), np.zeros(50)]
        self.assertEqual(visible(short, 10.0), [(0, len(short))])
        for gap in (12, 13):
            signal = np.r_[np.ones(40), np.zeros(gap), np.ones(40)]
            self.assertEqual(len(visible(signal, 0.5)), 1 if gap == 12 else 2)

    def test_oracle_cannot_recycle_one_interval(self):
        self.assertEqual(combinations([(0, 1)]), {frozenset([0]), frozenset([1])})
        self.assertIn(frozenset([0, 1]), combinations([(0, 1), (0,)]))

    def test_overlapping_fragments(self):
        result = reachable([(1, 5, 0), (3, 6, 1), (5, 6, 2)])
        self.assertIn(frozenset([0, 2]), result)
        self.assertNotIn(frozenset([0, 1]), result)
        self.assertNotIn(frozenset([1, 2]), result)

    def test_predictor_uses_visible_samples(self):
        n = 32768
        noise = np.random.default_rng(43).normal(size=(80, n))
        clip = noise + 0.5 * np.sin(2 * np.pi * 3600 * np.arange(n) / 48000)
        self.assertTrue(np.mean(abs(batch(clip, 3)[:, :, 4] - 3600) < 300) > 0.95)
        self.assertLess(np.mean(abs(batch(noise, 3)[:, :, 4] - 3600) < 300), 0.15)
        self.assertGreater(poison_check(clip[:2]), 0)
        self.assertGreater(poison_check(clip[:2], np.ones((2, 121))), 0)

    def test_exports(self):
        for p in POOLS:
            a = Signals(p)
            mask = load(OUT / p / "transfer.npz")["score_peak"]
            rows = table(OUT / p / "score_peak.tsv")
            self.assertEqual(set(a.uid[mask]), {r["uid"] for r in rows})
            self.assertEqual(len(rows), int(mask.sum()))
            self.assertTrue(all(float(r["end_s"]) > float(r["start_s"]) for r in rows))


if __name__ == "__main__":
    unittest.main()
