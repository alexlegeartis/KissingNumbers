"""Exact controls for the additional bisector terms, including a sign reversal."""

import json
import lzma
import os
import subprocess
import tempfile
import unittest
from math import comb
from pathlib import Path

from .__main__ import (
    EXT,
    HERE,
    NINE,
    RUN,
    bisector_grid,
    check_direct,
    compile_checker,
    read_bisectors,
    sharp24,
    triple,
)
from .common import capacities, capacity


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
            raw = lzma.decompress(((NINE if key == "9" else EXT) / row["blocks"]).read_bytes())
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

    def test_common_neighbors(self):
        self.assertEqual(sharp24(), 196560)
        data = {"grid": 4, "n": 9, "N": 362, "prices": [0] * 227}
        _, _, terms = bisector_grid(data, 4, [0], [0])
        self.assertEqual(terms, (360, 9, *data["prices"], *capacities()))
        self.assertEqual(len(capacities()), 159)
        for e, i, expected in ((16, -30, 1), (64, -6, 8), (256, 22, 30)):
            self.assertEqual(capacity(e, i), expected)
        for key, value in (("n", 10), ("N", 363), ("prices", [0] * 226),
                           ("prices", [0] * 386), ("prices", [0] * 226 + [-1])):
            with self.assertRaises(ValueError):
                bisector_grid(dict(data, **{key: value}), 4, [0], [0])
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "check"
            compile_checker(exe)
            plain, edge = [-100] * 27, [0] * 5
            triple(exe, 2, plain, edge=edge, bisectors=terms, threads=2)
            for start in (68, 121, 174):
                # On the all-zero triple each hinge vanishes and the
                # positive allowance at i=0 dominates the entire tensor.
                bad = list(terms)
                bad[2 + start + 30] = 1000
                with self.assertRaisesRegex(ValueError, "triple check failed"):
                    triple(exe, 2, plain, edge=edge, bisectors=bad, threads=3)
            for invalid in (0, 128, "1x"):
                with self.assertRaises(ValueError):
                    triple(exe, 2, plain, edge=edge, bisectors=terms, threads=invalid)

    def test_degree_reduction(self):
        # Check the majorant by a different formula for degree elevation.
        code = """
#include <array>
#include <algorithm>
#include <iostream>
#include <vector>
using I = __int128_t;
using Poly = std::vector<I>;
#include "quintic.hpp"
int main() {
  int n;
  while (std::cin >> n) {
    std::vector<long long> p(n + 1);
    for (auto& v : p) std::cin >> v;
    for (I v : quintic(p.data(), n)) std::cout << (long long)v << ' ';
    std::cout << std::endl;
  }
}
"""
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "reduce"
            subprocess.run(
                [os.getenv("CXX", "c++"), "-std=c++17", "-I", str(HERE),
                 "-x", "c++", "-", "-o", str(exe)], input=code, text=True, check=True,
            )
            lines = []
            for n in (16, 32, 36, 48, 52, 64, 72, 96, 104):
                lines.append([((29 * i**3 - 13 * i) % 161) - 80 for i in range(n + 1)])
                lines.append([(-1)**i * (10**12 + i) for i in range(n + 1)])
                lines.append([-12] * (n + 1))
            data = "".join(f"{len(p) - 1} " + " ".join(map(str, p)) + "\n" for p in lines)
            output = subprocess.check_output([exe], input=data, text=True).splitlines()
        for p, line in zip(lines, output, strict=True):
            n, q = len(p) - 1, list(map(int, line.split()))
            self.assertEqual(len(q), 6)
            for i, original in enumerate(p):
                raised = sum(q[k] * comb(5, k) * comb(n - 5, i - k)
                             for k in range(min(i, 5) + 1))
                self.assertGreaterEqual(raised, comb(n, i) * original)
            if min(p) == max(p):
                self.assertEqual(q, [-12] * 6)
