"""Controls for the optional projected search, separate from the exact reader."""

import unittest

try:
    import highspy
    import numpy as np
    import scipy
except ImportError as error:
    raise unittest.SkipTest("the search requires NumPy, SciPy and highspy") from error

from .refine_bands import (
    basis, derivatives, moving_peaks, read_bands, samples, search, verified_trial,
)


class SearchTests(unittest.TestCase):
    def test_derivatives(self):
        x = np.array([-1.0, -0.5, 0.0, 0.5])
        f = np.array([3, -2, 48])
        np.testing.assert_allclose(basis(49, 2, x) @ f, 2 - 2*x + 49*x*x)
        g, h = derivatives(49, f, x)
        np.testing.assert_allclose(g, 98*x - 2)
        np.testing.assert_allclose(h, 98)

    def test_moving_peak_across_jump(self):
        # The derivative changes sign twice inside a single coarse mesh cell.
        # On the two sides it is 2*(0.1-t) and 2*(0.1001-t).
        f = np.array([0, 0.1998, -48/49])
        q = np.array([1, 0.00015])
        ends = np.array([0.10005, 0.5])
        counts = np.array([1., 2.])
        peaks = moving_peaks(49, f, q, 0.5, ends, counts)
        np.testing.assert_allclose(peaks, [0.1, 0.1001], atol=1e-14)
        _, m, _ = samples(np.array([ends[0], ends[0] + 1e-10]), 0.49,
                          ends, counts, np.array([]))
        np.testing.assert_array_equal(m, [0, 0, 1, 2, 1, 2])

    def test_search_from_earlier_archive(self):
        row = read_bands(earlier=True)["50"]
        result = verified_trial((50, row, {}))
        self.assertLess(result["upper"], row["upper"])
        with self.assertRaises(ValueError):
            search(50, row, width=0.1)
        with self.assertRaises(RuntimeError):
            verified_trial((50, dict(row, upper=1), {}))
