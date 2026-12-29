"""Small checks for thresholds, dimension constraints and malformed witnesses."""
from pathlib import Path
import unittest

import numpy as np

import verify as check


class ExtraTests(unittest.TestCase):
    def test_exact_limit(self):
        # Both sides of an integer boundary, including the rational tie.
        a = np.array([3, 3, 3, 4, 2, 9, 10, 9, 6])
        b = np.array([0, 1, -1, 0, 0, 0, -1, -1, 2])
        np.testing.assert_array_equal(check.threshold(a, b), [7, 6, 7, 6, 7, 5, 5, 5, 5])

    def test_steiner_quadruples(self):
        from itertools import combinations
        with np.load(Path(__file__).with_name("added.npz")) as data:
            v = data["82_base"]
            supports = {tuple(np.flatnonzero(x)) for x in v if np.count_nonzero(x) == 4}
            self.assertEqual(len(supports), 30)
            self.assertEqual(len({t for b in supports for t in combinations(b, 3)}), 120)
            _, _, limit = check.tails(None, data, 82)
            self.assertEqual(limit.min(), 5)
            self.assertTrue(np.all((limit == 5).sum(axis=1) == 8))

    def test_duplicate_tail(self):
        with np.load(Path(__file__).with_name("added.npz")) as data:
            altered = {k:data[k] for k in ("82_base", "82_tails")}
            altered["82_base"][0] = altered["82_base"][1]
            altered["82_base"][250] = altered["82_base"][251]
            with self.assertRaises(AssertionError):
                check.tails(None, altered, 82)

    def test_invalid_line(self):
        for line in (0, 24*4096):
            with self.assertRaises(AssertionError):
                check.check_orbits(np.array([[line, 31, 42, 0]]), 1, None, None, None)


if __name__ == "__main__":
    unittest.main()
