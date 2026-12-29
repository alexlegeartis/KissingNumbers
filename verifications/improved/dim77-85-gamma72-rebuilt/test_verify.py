"""Distance regressions in the Γ72 lifts. Run with python -B test_verify.py."""
from pathlib import Path
import unittest

import numpy as np

import verify


# Dimension, phases and first B label from research/gamma72-distance-20261229.
CASES = (
    (77, 63, 122, 6903344), (78, 77, 58, 11637962), (79, 18, 20, 11637962),
    (80, 53, 112, 9091325), (81, 83, 124, 9518435), (82, 35, 28, 11145556),
    (83, 80, 100, 7525294), (84, 13, 52, 6903344), (85, 99, 6, 11637962),
)


class DistanceTests(unittest.TestCase):
    def test_withdrawn_pairs(self):
        with np.load(Path(__file__).with_name("witness.npz"), allow_pickle=False) as data:
            B = verify.span(data["b_basis"])
            H = data["subspace"].astype(int)
            six = data["six"].astype(int)
        contact = np.array([[False, True], [True, False]])
        rows = np.arange(2)
        for d, p, q, b in CASES:
            with self.subTest(dimension=d):
                i, = np.flatnonzero(B == b)
                common = six[0, i]
                u, v = six[1, i ^ H[[p, q]]]
                if u @ v < 0:
                    v = -v
                self.assertEqual([x @ x for x in (common, u, v)], [48]*3)
                self.assertEqual(u @ v, 16)
                # Full dot = 5, including tail product one and frame scale 1/8.
                self.assertEqual((common @ common + u @ v)//16 + 1, 5)
                for keys, edge, sign, valid in (
                        ([i, i], contact, 1, False), ([i, i], contact, -1, True),
                        ([i, i], contact & False, 1, True), ([i, i+1], contact, 1, True)):
                    args = (np.array(keys), rows, edge, np.stack((u, sign*v)), 6)
                    if valid:
                        verify.check_shared(*args)
                    else:
                        with self.assertRaises(AssertionError):
                            verify.check_shared(*args)

    def test_norm_eight_threshold(self):
        # Synthetic norm-eight frame coordinates with raw products 2 and 4.
        args = (np.zeros(2, int), np.arange(2), np.array([[False, True], [True, False]]))
        v = np.zeros((2, 24), int)
        v[0, 0] = 8
        v[1, :5] = [2, 6, 4, 2, 2]
        verify.check_shared(*args, v, 8)
        v[1, :5] = [4, 4, 4, 4, 0]
        with self.assertRaises(AssertionError):
            verify.check_shared(*args, v, 8)

    def test_tail_sign_at_equality(self):
        p = np.array([3, -3, 0, 1, -1, 2, -2, 0])
        q = np.array([-3, 3, 0, -1, 1, -1, 1, 1])
        np.testing.assert_array_equal(verify.positive(p, q, 1), [0, 0, 0, 0, 0, 1, 0, 1])
        np.testing.assert_array_equal(verify.positive(p, q, 3), [0, 1, 0, 0, 1, 1, 0, 1])


if __name__ == "__main__":
    unittest.main()
