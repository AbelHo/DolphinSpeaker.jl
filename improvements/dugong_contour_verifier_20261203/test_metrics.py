"""Small synthetic contracts for natural-prevalence event metrics."""
from pathlib import Path
import unittest
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from metrics import Scored, budget, calibrate, evaluate
from corpus import Recording
from labels import Label


def label(start, kind="chirp", faint=False, low=4000, high=6000):
    return Label("recording.flac", "1", start, start + 1, low, high, kind, faint, kind)


def row(start, score, kind=0, low=4000, high=6000):
    return [start, start + 1, low, high, score, kind, start + 0.5, 0]


def scored(name, labels, rows, frames=48_000 * 3600):
    path = Path("/synthetic") / name / f"202604{name[-2:]}_000000.flac"
    record = Recording(path, frames, 1, labels)
    array = np.asarray(rows, dtype=float).reshape(-1, 8)
    return Scored(record, array.copy(), array.copy(), array.copy(), array[:, 4].copy())


class MetricsTests(unittest.TestCase):
    def test_scored_validates_alignment(self):
        with self.assertRaisesRegex(ValueError, "align"):
            Scored(Recording(Path("x.flac"), 100, 1, []), np.empty((0, 8)),
                   np.empty((0, 8)), np.asarray([row(0, 0.5)]), np.empty(0))

    def test_calibration_returns_frozen_objectives_and_infeasible_flag(self):
        item = scored("D1_080426", [label(1), label(5, "trill")],
                      [row(1, .9), row(5, .8, 1), row(20, .7)])
        item.scores = np.asarray([.7, .95, .6])
        result = calibrate([item])
        self.assertEqual(set(result["cutoffs"]), {"f1", "f2", "recall_first"})
        self.assertTrue(result["feasibility"]["recall_first"])
        self.assertEqual(result["operating_points"]["recall_first"]["tp"], 2)
        self.assertNotEqual(item.boxes[0, 4], item.scores[0])

    def test_recall_first_reports_infeasible_proposal_ceiling(self):
        item = scored("D1_080426", [label(1), label(5, "trill")], [row(1, .8)])
        result = calibrate([item])
        self.assertFalse(result["feasibility"]["recall_first"])
        self.assertIsNone(result["cutoffs"]["recall_first"])
        self.assertEqual(result["feasibility"]["proposal_ceiling"]["recalls"], [1.0, 0.0])

    def test_budget_is_global_exact_and_stable_on_equal_scores(self):
        a = scored("D1_080426", [], [row(5, .5), row(15, .5)], frames=48_000 * 1800)
        b = scored("D1_120426", [], [row(25, .5)], frames=48_000 * 1800)
        mask = budget([b, a], 2)
        self.assertEqual(sum(int(x.sum()) for x in mask.values()), 2)
        self.assertEqual(mask[a.recording.key].tolist(), [True, True])
        self.assertEqual(mask[b.recording.key].tolist(), [False])

    def test_evaluate_reports_strict_subgroups_stages_and_joint_ceiling(self):
        labels = [label(1, faint=True), label(4, "trill", low=9000, high=11000)]
        item = scored("D1_080426", labels,
                      [row(1.1, .9), row(4.1, .8, 0, 9000, 11000), row(20, .7)])
        # Admission filtering can exclude a suppressed row while keeping source arrays intact.
        item.boxes = item.reduced[[0, 2]].copy()
        item.scores = item.boxes[:, 4].copy()
        result = evaluate([item])
        primary = result["thresholds"]["0.3"]
        strict = result["thresholds"]["0.5"]
        self.assertEqual(primary["tp"], 1)
        self.assertEqual(primary["fn"], 1)
        self.assertEqual(primary["subgroups"]["faint"]["tp"], 1)
        self.assertEqual(primary["by_type"]["chirp"]["tp"], 1)
        self.assertEqual(result["stages"]["suppressed"]["0.3"]["tp"], 2)
        self.assertEqual(result["stages"]["admission"]["0.3"]["tp"], 1)
        self.assertEqual(result["ceilings"]["joint_time_band"]["tp"], 1)
        self.assertEqual(result["ceilings"]["time_shift_37_percent"]["detections"], 2)
        self.assertEqual(strict["tp"], 1)

    def test_same_offset_in_other_recording_cannot_match(self):
        annotated = scored("D1_080426", [label(2)], [])
        unrelated = scored("D1_120426", [], [row(2, .9)])
        observed = evaluate([annotated, unrelated], diagnostics=False)["thresholds"]["0.3"]
        self.assertEqual((observed["tp"], observed["fp"], observed["fn"]), (0, 1, 1))
        self.assertEqual(observed["subgroups"]["isolated"]["total"], 1)

    def test_selected_mask_must_match_admission_boxes(self):
        item = scored("D1_080426", [], [row(1, .8)])
        with self.assertRaisesRegex(ValueError, "align"):
            evaluate([item], {item.recording.key: np.zeros(2, dtype=bool)})


if __name__ == "__main__":
    unittest.main()
