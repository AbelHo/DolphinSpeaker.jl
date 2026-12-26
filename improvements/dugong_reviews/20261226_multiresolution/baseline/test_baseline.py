"""Regression checks using the frozen April data and small synthetic fixtures."""

from io import BytesIO
import unittest
from unittest.mock import patch

import numpy as np
import soundfile as sf

import baseline as b
import pcm_background as bg


class Baseline(unittest.TestCase):
    def test_family_overlap_and_optima(self):
        # A and B compete across different bands. C starts at their exclusive end.
        choices = b.support.reachable([(0, 10, 0), (2, 10, 1), (10, 20, 2)])
        status, total, frontier = b.optima({0: choices}, np.zeros(3, bool))
        self.assertEqual(status, {0: "exchange", 1: "exchange", 2: "fixed"})
        self.assertEqual(total, 2)
        self.assertEqual(frontier, {(2, 0)})
        # An alternative parent resolves the conflict.
        status, total, _ = b.optima(
            {0: choices, 1: {frozenset([1])}}, np.zeros(3, bool)
        )
        self.assertEqual(set(status.values()), {"fixed"})
        self.assertEqual(total, 3)

    def test_cross_type_tradeoff(self):
        options = {0: {frozenset([0]), frozenset([1])}}
        status, total, frontier = b.optima(options, np.array([False, True]))
        self.assertEqual(status, {0: "fixed", 1: "fixed"})
        self.assertEqual(total, 1)
        self.assertEqual(frontier, {(1, 0), (0, 1)})

    def test_background(self):
        start = bg.SIDE + bg.GAP
        stop = start + 3000
        clock = np.arange(stop + bg.GAP + bg.SIDE) / 48000
        signal = 0.1 * np.sin(2 * np.pi * 2000 * clock) + 0.5 * np.sin(
            2 * np.pi * 16000 * clock
        )
        signal[bg.SIDE : stop + bg.GAP] = 1
        stream = BytesIO()
        sf.write(stream, signal, 48000, format="WAV", subtype="DOUBLE")
        stream.seek(0)
        with sf.SoundFile(stream) as source:
            self.assertAlmostEqual(
                bg.noise(source, start, stop), 10 * np.log10(0.005), places=6
            )

    def test_reproduce(self):
        # Rebuild in memory and compare every saved field, including each witness.
        def compare(name, rows):
            saved = b.table(b.HERE / name)
            self.assertEqual(len(saved), len(rows), name)
            for i, (expected, actual) in enumerate(zip(saved, rows)):
                self.assertEqual(
                    expected, {k: str(v) for k, v in actual.items()}, (name, i)
                )

        with patch.object(b, "write", side_effect=compare):
            b.main()


if __name__ == "__main__":
    unittest.main()
