"""Regression coverage for exact clocks, edge decoding and frozen feedback arithmetic."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.signal import resample_poly
import soundfile as sf
import torch

from decoder import EMPTY, decode, heuristics, merge, segments, stream
from drasdic_metrics import cutoff_snapshot, select_budget, scored, true_ids
from feedback import arms_for
from inference import MODEL_HOP, STRIDE, WINDOW, block_audio, n_windows, scores
from qualification import SR
from corpus import Recording
from labels import Label


class StubNetwork:
    def encode_audio(self, batch):
        base = torch.arange(WINDOW // MODEL_HOP, dtype=torch.float32)
        return base[None, :, None].expand(len(batch), -1, -1)

    def decoder(self, value):
        return value

    def head(self, value):
        return value


class Regression(unittest.TestCase):
    def test_resampling_and_tails(self):
        data = np.random.default_rng(42).standard_normal(6457).astype(np.float32)
        with TemporaryDirectory() as temp:
            path = Path(temp) / "wave.wav"
            sf.write(path, data, SR, subtype="FLOAT")
            with sf.SoundFile(path) as source:
                for stretch in (1, 2):
                    first = block_audio(source, 0, 4500, stretch)
                    last = block_audio(source, 4500, len(data) - 4500, stretch)
                    np.testing.assert_array_equal(np.r_[first, last], resample_poly(data, stretch, 3))

    def test_window_selection_and_trim(self):
        length = WINDOW + STRIDE + 1
        wave = np.zeros(length, dtype=np.float32)
        stub = StubNetwork()
        support = torch.zeros((3, 100, 1))
        result = scores(stub, support, wave, 0., "cpu", "fp32", 2, 4)
        self.assertEqual(n_windows(length), 3)
        self.assertEqual(result.shape, (3, 751))
        expected = np.r_[np.arange(375), np.arange(125, 375), np.arange(125, 251)]
        np.testing.assert_array_equal(result, np.tile(expected, (3, 1)))

    def test_edge_decode_and_source_clock(self):
        p = np.array([.9, .1, .8, .8, .1, .9], dtype=np.float32)
        np.testing.assert_array_equal(segments(p, .5, 0, 1), [[0, 1, 0], [2, 4, 2], [5, 6, 5]])
        np.testing.assert_array_equal(segments(p, .5, 2, 1), [[0, 6, 0]])
        self.assertEqual(heuristics(.10, 2), (5, 5))
        out = stream(p, .5, (0, 1), 0, 2, 5 * SR // 100 + 73)
        self.assertAlmostEqual(out[-1, 1], .05 + 73 / SR)
        self.assertEqual(len(decode(np.tile(p, (2, 1)), None, [0., 0.], 1, SR, [[], []])[0]), 0)

    def test_suppression_and_review_backfill(self):
        rows = EMPTY.copy()
        base = [.10, .20, 0., 0., .90, 0, .15, 1]
        repeated = [.11, .20, 0., 0., .89, 1, .15, 1]
        nearby = [.22, .29, 0., 0., .60, 1, .24, 1]
        rows = np.array([base, repeated, nearby])
        merged, rank, suppressed = merge(rows, [np.array([])] * 2)
        self.assertEqual(suppressed, 1)
        np.testing.assert_array_equal(merged, [base, nearby])
        file = Recording(Path("folder/file.flac"), SR * 3600, 1, [Label("file.flac", "1", .10, .20, 0., 100., "trill", False, "trill")])
        self.assertEqual(len(true_ids(file, merged, .50)), 1)
        self.assertEqual(len(true_ids(file, merged, .50, typed=True)), 0)
        selected, counts = select_budget([scored(file, merged, rank)], 3)
        self.assertEqual((len(selected[0].boxes), counts["shortfall"]), (2, 1))

    def test_feedback_votes_and_nuisance_phase_control(self):
        lineage = [("source", "chirp", None), ("source", "trill", None), ("call", "chirp", 1),
                   ("nuisance", "water", 2), ("sham", "water", 2), ("call", "trill", 4),
                   ("nuisance", "diffuse", 5), ("sham", "diffuse", 5)]
        raw = np.array([[1., 0.], [2., 0.], [5., 0.], [-1., -2.], [1., 2.], [8., 0.], [2., 3.], [-3., -2.]])
        y = arms_for(raw, lineage)
        np.testing.assert_array_equal(y["0"], raw[:2])
        np.testing.assert_array_equal(y["3_positives"][:, 0], [3., 2.])
        np.testing.assert_array_equal(y["5_positives"][:, 0], [3., 5.])
        self.assertTrue((y["5_nuisance"] < y["3_nuisance"] + [0., 0.]).any())
        self.assertTrue((y["3_sham"] < y["3_nuisance"]).all())

    def test_infeasible_grid_keeps_empty_cut_distinct(self):
        metrics = {"0.3": dict(f2=0., recalls=[0., 0.], hits=[0, 0], reviews=0)}
        result = cutoff_snapshot([dict(cut=None, metrics=metrics)], reference_hits=[1, 1])
        self.assertIsNone(result["f2"]["cut"])
        self.assertIsNone(result["recall_match"])
        self.assertIsNone(result["recall_first"])


if __name__ == "__main__":
    unittest.main()
