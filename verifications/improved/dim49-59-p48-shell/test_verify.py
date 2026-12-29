"""Small regression tests for the edit decoder. Run with Python 3.10+."""

import unittest

import numpy as np

from verify import apply_edits, edits_by_line, rebuild


class EditTests(unittest.TestCase):
    def test_sort_and_split(self):
        parts = edits_by_line(np.array([[2, 0], [0, 3], [0, 0]]), 3, 4)
        self.assertEqual([x.tolist() for x in parts], [[0, 3], [], [0]])

    def test_bad_indices(self):
        for bad in ([[3, 0]], [[0, 4]], [[0, -1]], [[-1, 0]],
                    [[1, 2], [1, 2]], [[1, 0, 0]], [[0.0, 1.0]]):
            with self.subTest(bad=bad), self.assertRaises(AssertionError):
                edits_by_line(np.array(bad), 3, 4)

    def test_invalid_moves(self):
        before = np.array([4, 6])
        for drop, add in (([5], []), ([], [4]), ([4], [4]), ([4, 6], [])):
            with self.subTest(drop=drop, add=add), self.assertRaises(AssertionError):
                apply_edits(before, np.array(drop, dtype=int), np.array(add, dtype=int))

    def test_edits_to_two_lines(self):
        # The same local row can occur on different lines. A new row index is
        # admissible only on insertion, since the base has no such index.
        old = {"50_sizes": np.array([2, 2]), "50_gaps": np.array([0, 3, 1, 2])}
        edits = {"50_drop": np.array([[0, 3]]), "50_add": np.array([[0, 4], [1, 4]]),
                 "50_T": np.array([1, 2])}
        data, removed, added = rebuild(50, old, edits, 2, 4, 5)
        self.assertEqual((removed, added), (1, 2))
        self.assertEqual(data["50_sizes"].tolist(), [2, 3])
        self.assertEqual(data["50_gaps"].tolist(), [0, 4, 1, 2, 1])
        np.testing.assert_array_equal(data["50_T"], edits["50_T"])
        edits["50_drop"] = np.array([[1, 4]])
        with self.assertRaises(AssertionError):
            rebuild(50, old, edits, 2, 4, 5)


if __name__ == "__main__":
    unittest.main()
