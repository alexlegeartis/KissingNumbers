"""Small rejection tests. Run with python -B test_verify.py."""
import unittest

import numpy as np

import verify as v


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with np.load(v.PARENT / "certificate.npz") as base:
            cls.g = base["gram"]
        with np.load(v.HERE / "certificate.npz") as data:
            cls.pool = data["pool"]
            cls.matrices = data["50_T"].astype(np.int64)
        cls.empty = np.empty((0, 48), dtype=np.int64)

    def test_bad_indices(self):
        for gaps in ([0, 0], [1, -1], [1, 3], [0], [0.0, 1.0]):
            with self.subTest(gaps=gaps), self.assertRaises(AssertionError):
                list(v.decode(np.array([2]), np.array(gaps), 1, 4))

    def test_world_ownership(self):
        ts = self.matrices[:2].copy()
        data = {"50_T": ts, "50_sizes": np.array([1, 1]), "50_gaps": np.array([0, 0])}

        def check(reserved=self.empty):
            return v.verify_assignment(data, 50, self.g, self.pool, None, 2, reserved)

        self.assertEqual(check(), (2, 0, 0))
        with self.assertRaises(AssertionError):
            check(self.pool[:1] @ ts[0])
        ts[1] = ts[0]
        with self.assertRaises(AssertionError):
            check()
        ts[1] *= 2
        with self.assertRaises(AssertionError):
            check()

    def test_conflict_mask(self):
        pool = self.pool[:v.PREFIX+1].astype(np.int64)
        conflicts = np.flatnonzero(pool[:v.PREFIX] @ (self.g @ pool[-1]) > 2)
        self.assertGreater(len(conflicts), 0)
        data = {"49_T": self.matrices[:1], "49_sizes": np.array([2]),
                "49_gaps": np.array([conflicts[0], v.PREFIX-conflicts[0]])}
        for mode in (v.conflicts(pool, self.g), None):
            with self.assertRaises(AssertionError):
                v.verify_assignment(data, 49, self.g, pool, mode, 1, self.empty)


if __name__ == "__main__":
    unittest.main()
