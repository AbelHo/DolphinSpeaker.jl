import unittest

import numpy as np

from assemble import DT, SR, link, variants


def box(start, end, low, high):
    return [start, end, low, high, .5, 0, (start+end)/2, 0]


class AssemblyTests(unittest.TestCase):
    def test_geometry_has_no_transitive_bridge(self):
        rows = np.array([box(0, .3, 2000, 3000), box(.08, .38, 2000, 3000), box(.16, .46, 2000, 3000)])
        output = variants(rows, np.array([3., 2., 1.]), np.full(3, -1), np.empty((0,5), int), SR)
        self.assertEqual(output[1][1].tolist(), [0, 0, 2])

    def test_long_fragments_share_one_path_but_disjoint_bands_survive(self):
        rows = np.array([box(.16, .27, 1700, 2450), box(.28, .42, 1700, 2450), box(.26, .41, 3800, 4800)])
        info = np.array([[20, 90, 39, 49, 67], [51, 75, 84, 90, 24]])
        output = variants(rows, np.array([.8, .9, .6]), np.array([0, 0, 1]), info, SR)
        np.testing.assert_equal(output[2][1], [1, 1, 2])
        np.testing.assert_equal(output[2][0], rows)
        self.assertGreater(output[3][0][1,1]-output[3][0][1,0], .26)
        self.assertEqual(output[3][1][2], 2)

    def test_short_path_does_not_join_separate_chirps(self):
        rows = np.array([box(0, .08, 2000, 2750), box(.11, .19, 2100, 2900)])
        info = np.array([[0, 35, 45, 60, 35]])
        output = variants(rows, np.array([.9, .8]), np.array([0, 0]), info, SR)
        np.testing.assert_equal(output[2][1], [0, 1])

    def test_ambiguous_crossing_breaks_instead_of_switching_tracks(self):
        peaks = np.array([[20, 26], [21, 25], [22, 24], [23, -1], [24, 22], [25, 21]], np.int16)
        ids, _ = link(peaks)
        self.assertNotEqual(ids[0,0], ids[0,1])
        self.assertEqual(ids[0,0], ids[2,0])
        self.assertEqual(ids[0,1], ids[2,1])
        self.assertTrue(set(ids[0]).isdisjoint(ids[-1]))

    def test_same_band_tracks_separated_by_longer_gap(self):
        peaks = np.array([[40], [41], [42], [-1], [-1], [-1], [42], [41], [40]], np.int16)
        ids, _ = link(peaks)
        self.assertEqual(ids[0,0], ids[2,0])
        self.assertEqual(ids[6,0], ids[8,0])
        self.assertNotEqual(ids[2,0], ids[6,0])

    def test_empty_and_extent_clock(self):
        for rows, ids in variants(np.empty((0,8)), np.empty(0), np.empty(0, np.int32), np.empty((0,5), int), 0):
            self.assertEqual(rows.shape, (0,8))
            self.assertEqual(len(ids), 0)
        rows = np.array([box(0, 9*DT, 1700, 2450)])
        result = variants(rows, np.ones(1), np.zeros(1,np.int32), np.array([[0,8,39,49,9]]), SR)[-1][0]
        self.assertEqual(result[0,0], 0)
        self.assertEqual(result[0,1]*SR, round(result[0,1]*SR))


if __name__ == "__main__":
    unittest.main()
