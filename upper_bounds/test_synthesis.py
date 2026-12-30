"""Small independent checks on the December 30 arguments."""

import csv
import json
import unittest
from fractions import Fraction as Q
from itertools import product
from math import comb

from . import bands, pfender, ranks
from .ablation import read
from .coupled import compact_blocks
from .kernel import direct

D = pfender.HERE


class RankTests(unittest.TestCase):
    def test_prefix_comparison(self):
        # Exhaust the feasible allocations, including nonmonotone raw capacities.
        for counts in product(range(4), repeat=3):
            feasible = [k for k in product(range(4), repeat=3)
                        if all(sum(k[:i+1]) <= c for i, c in enumerate(counts))]
            for scores in product((0, 1, 3), repeat=3):
                groups = list(ranks.rank_groups(list(zip(scores, counts))))
                for eps in (0, 1, 2):
                    exact = max(sum(k[i]*max(0, scores[i]-eps) for i in range(3))
                                for k in feasible)
                    self.assertEqual(sum(m*max(0, v-eps) for v, m in groups), exact)

    def test_strips(self):
        rows = [(Q(1, 8), Q(3, 16), 5, 6), (Q(3, 16), Q(1, 4), 8, 2),
                (-Q(1, 4), -Q(1, 8), 3, 4), (Q(1, 4), Q(2, 5), 1, 1)]
        got = ranks.shared_residuals(rows)
        self.assertCountEqual([(v, m) for _, _, v, m in got], [(8, 2), (5, 4), (3, 4), (1, 1)])
        with self.assertRaises(ValueError):
            ranks.shared_residuals([(Q(1, 8), Q(2, 5), 1, 2)])

    def test_joint_envelope(self):
        unit = bands.SCALE
        def row(*values):
            return [x*unit for x in values]

        base = row(-2, 3, -1)
        groups = [(2, (row(0, 2, 0), row(1, -3, 3), row(0, 0, 0))),
                  (5, (row(2, -1, 1), row(-2, 0, 2))),
                  (3, (row(0, 0, 0), row(1, 1, 1)))]
        bound = ranks.joint_peak(base, groups)
        for i in range(101):
            t = Q(i, 100)

            def at(p):
                return sum(comb(2, j)*t**j*(1-t)**(2-j)*x for j, x in enumerate(p)) / unit

            self.assertLessEqual(at(base) + sum(m*max(map(at, o)) for m, o in groups), bound)

    def test_projection_limits(self):
        a = Q(49, 100)
        self.assertEqual(ranks.two_coordinates(49, a, 2*a*a-1), 1)
        self.assertEqual(ranks.two_coordinates(49, a, 2*a*a-1-Q(1, 100)), 0)
        with self.assertRaises(ValueError):
            ranks.two_coordinates(49, a-Q(1, 100), 0)
        # At mean a the comparison uses zero difference at minimum height.
        h2 = 2*a*a
        self.assertEqual(ranks.two_coordinates(49, a, 0),
                         min(bands.capacity(n, h2) for n in (48, 49)))

    def test_selected(self):
        with (D / "ranked.csv").open(newline="") as src:
            rows = list(csv.DictReader(src))
        index = json.loads((D / "ranked_49_96.json").read_text())
        self.assertEqual([int(r["dimension"]) for r in rows], list(range(49, 97)))
        for r in rows:
            self.assertEqual(index[r["dimension"]],
                             dict(upper=int(r["selected"]), layers=int(r["layers"])))
            self.assertLessEqual(int(r["selected"]), int(r["joint_16"]))
        for key, count in (("shared_only", 33), ("selected", 37)):
            self.assertEqual(sum(int(r[key]) < int(r["original"]) for r in rows), count)
        for key, count in (("caps", 40), ("mass", 19), ("band", 48)):
            self.assertEqual(sum(int(r["without_"+key]) > int(r["selected"]) for r in rows), count)


class ControlTests(unittest.TestCase):
    def test_zero_blocks(self):
        matrix = [[[1, 0], [1]], [[0]]]
        direct(10, matrix, 1, allow_zero=True)
        for x in (0, -1):
            with self.assertRaises(ValueError):
                direct(10, [matrix[0], [[x]]], 1, allow_zero=x < 0)

    def test_rounding(self):
        small = compact_blocks(read(9))
        for x in small["b"] + [x for block in small["Y"] for row in block for x in row]:
            self.assertEqual(x % (1 << 184), 0)

    def test_pfender(self):
        data = json.loads((D / "pfender_witnesses.json").read_text())
        self.assertEqual(pfender.check(10, 547, data["10"]), 594)
        with self.assertRaisesRegex(ValueError, "insufficient mass"):
            pfender.check(10, 594, data["10"])
        with self.assertRaisesRegex(ValueError, "constraint"):
            pfender.check(10, 547, [[-pfender.U, 1000*pfender.U]])
        with self.assertRaisesRegex(ValueError, "moment"):
            pfender.check(10, 547, [[0, 1000*pfender.U]])
        self.assertFalse(pfender.tail_ok(10, [(-pfender.U, pfender.U)]))


if __name__ == "__main__":
    unittest.main()
