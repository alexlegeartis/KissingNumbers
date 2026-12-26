"""Exact controls for the additional bisector terms, including a sign reversal."""

import json
import lzma
import subprocess
import tempfile
import unittest
from pathlib import Path

from .__main__ import (
    EXT,
    RUN,
    bisector_grid,
    check_direct,
    compile_checker,
    read_bisectors,
    triple,
)


class BisectorTests(unittest.TestCase):
    def test_rounding_and_validation(self):
        data = {"grid": 3, "N": 4, "prices": [0] * 47}
        v, e, terms = bisector_grid(data, 5, [-5, -4, -3], [3, 4, 5])
        self.assertEqual(v, [-1, -1, 0])
        self.assertEqual(e, [1, 1, 2])
        self.assertEqual(terms, (2, *data["prices"]))
        for key, value in [
            ("grid", 6), ("grid", -1), ("grid", True), ("prices", [0] * 46),
            ("prices", [0] * 46 + [-1]), ("prices", [1 << 41] * 47),
            ("prices", [True] * 47),
        ]:
            with self.assertRaises(ValueError):
                bisector_grid(dict(data, **{key: value}), 5, [1], [1])

    def test_index_and_hash(self):
        rows = read_bisectors(json.loads((RUN / "certificates.json").read_text()))
        for key, row in rows.items():
            raw = lzma.decompress((EXT / row["blocks"]).read_bytes())
            data = json.loads(raw)
            self.assertEqual((data["n"], data["N"]), (int(key), row["N"]))
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                check_direct(int(key), {"upper": row["N"]}, dict(row, sha256=""), None)

    def test_positive_price_prevents_early_success(self):
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "check"
            compile_checker(exe)
            plain, edge = [-100] * 27, [0] * 5
            triple(exe, 2, plain, edge=edge, bisectors=(2, *([0] * 47)))
            # At (-1/2,0,0) either sign contributes +1000/2 on the
            # first edge. The Gram determinant is 3/4. The other two
            # prices are zero. The unpriced tensor alone would pass.
            for i in [7, 22]:
                prices = [0] * 47
                prices[i] = 1000
                with self.assertRaisesRegex(ValueError, "triple check failed"):
                    triple(exe, 2, plain, edge=edge, bisectors=(2, *prices))
                prices[i] = -1
                with self.assertRaises(ValueError):
                    triple(exe, 2, plain, edge=edge, bisectors=(2, *prices))
            # Difference terms use a shared price for both orientations.
            # At (1/2,0,0) their sum on that edge is +1000.
            with self.assertRaisesRegex(ValueError, "triple check failed"):
                triple(exe, 2, plain, edge=edge, bisectors=(2, *([0] * 46), 1000))
            with self.assertRaises(ValueError):
                triple(exe, 2, plain, edge=edge, bisectors=(8193, *([0] * 47)))

    def test_integer_cap_counts(self):
        data = {"grid": 5, "n": 10, "N": 549, "prices": [0] * 68}
        _, _, terms = bisector_grid(data, 5, [0], [0])
        self.assertEqual(terms, (547, 10, *data["prices"]))
        for key, value in [
            ("n", 0), ("n", 9.5), ("prices", [0] * 67), ("prices", [0] * 67 + [-1]),
        ]:
            with self.assertRaises(ValueError):
                bisector_grid(dict(data, **{key: value}), 5, [0], [0])
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "check"
            compile_checker(exe)
            plain, edge = [-100] * 27, [0] * 5
            triple(exe, 2, plain, edge=edge, bisectors=terms)
            for bad in (3, 49):
                with self.assertRaises(ValueError):
                    triple(exe, 2, plain, edge=edge, bisectors=(547, bad, *terms[2:]))
            # At the first knot of each group take both other inner
            # products zero. The allowance exceeds 100 and the hinge
            # vanishes. The checker must reject the combined expression.
            for start in (47, 52, 56, 59, 62, 64, 66):
                prices = [0] * 68
                prices[start] = 1000
                with self.assertRaisesRegex(ValueError, "triple check failed"):
                    triple(exe, 2, plain, edge=edge, bisectors=(547, 10, *prices))
