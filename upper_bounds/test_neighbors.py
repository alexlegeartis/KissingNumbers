"""Positive and negative controls for the projected neighborhood certificate."""

import json
import lzma
import tempfile
import unittest
from fractions import Fraction as Q
from pathlib import Path

from .__main__ import NINE, compile_checker, triple
from .common import capacities, capacity
from .neighbors import adaptive, cells, corrections, cutoff, projection


def witness():
    return json.loads(lzma.decompress((NINE / "neighbors_9.json.xz").read_bytes()))


def evaluate(row, x):
    return sum(c * x**j for j, c in enumerate(row))


class NeighborTests(unittest.TestCase):
    def test_support_endpoints(self):
        slopes = list(adaptive())
        self.assertEqual(len(slopes), 144)
        for i, e, j in zip(range(-75, -3), slopes[::2], slopes[1::2], strict=True):
            L = 1 + Q(i + 1, 128)
            self.assertLessEqual(j, L / (1 - L))
            if j == 9:
                self.assertGreaterEqual((1 - Q(1, e)) ** 2, L)
            else:
                k = j + 1
                self.assertGreaterEqual((k - Q(1, e)) ** 2, L * k * (k + 1))
        for e in (96, 256):
            a = Q(1, 2) - Q(1, e)
            s = (Q(1, 2) - a * a) / (1 - a * a)
            self.assertTrue(s <= Q(cutoff(e), 2**21) < s + Q(1, 2**21))

    def test_dimension_dependent_allowances(self):
        for n in range(9, 49):
            it = iter(adaptive(n))
            for i in range(-75, -3):
                e, j = next(it), next(it)
                B = 1 + Q(i + 1, 128)
                self.assertEqual(j, min(n, B // (1 - B)))
                self.assertTrue(1 <= e <= 256)
                if j == n:
                    self.assertGreaterEqual((1 - Q(1, e)) ** 2, B)
                else:
                    k = j + 1
                    self.assertGreater((k - Q(1, e)) ** 2, B * k * (k + 1))
        self.assertEqual(capacity(64, -6, 10, 546), 9)  # Obtuse residuals.
        self.assertEqual(capacity(256, 22, 10, 546), 39)  # Cubic.
        self.assertEqual(capacity(16, 22, 14, 3100), 3100)  # Trivial bound.
        self.assertEqual(capacity(256, 22, 10, 17), 17)
        with self.assertRaises(ValueError):
            tuple(adaptive(8))

    def test_adaptive_only(self):
        data = dict(n=10, N=548, prices=[0] * 436, local=[])
        extra = corrections(data, None)
        self.assertEqual(extra, [0] * 72 + list(adaptive(10)) + [0] * 137 + [0])
        for bad in (dict(prices=[0] * 435), dict(local=[{"e": 96}]), dict(n=9)):
            with self.assertRaisesRegex(ValueError, "invalid neighborhood"):
                corrections(dict(data, **bad), None)
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "check"
            compile_checker(exe)
            # N - 2 exceeds the old 8192 limit. Keep the product with
            # every price within 2^53, even on the first, coarse mesh.
            m = 1 << 14
            terms = [m, 18, *([0] * 227), *capacities(18, m)]
            fine = [0] * 72 + list(adaptive(18)) + [0] * 137 + [0]

            def check():
                triple(exe, 2, [-100] * 27, edge=[0] * 5, bisectors=terms, neighborhood=fine)

            check()
            terms[2] = (1 << 39) + 1
            with self.assertRaises(ValueError):
                check()
            terms[2] = 0
            fine[72 + 1] = 19
            with self.assertRaises(ValueError):
                check()


    def test_diagonal_and_outward_rounding(self):
        for block in witness()["local"]:
            poly, _, _ = projection(block)
            bias = block["bias"]
            for t in (Q(-1), Q(-1, 3), Q(0), Q(1, 3)):
                # Evaluate the principal matrices as quadratic forms.
                value = 2 * evaluate(bias[:-1], t)
                for k, Y in enumerate(block["Y"]):
                    value += (1 - t * t) ** k * sum(
                        Y[min(i, j)][abs(i - j)] * t**(i + j)
                        for i in range(len(Y)) for j in range(len(Y))
                    )
                self.assertEqual(evaluate(poly, t), value / bias[-1])
            scaled = [c * 359 * 10**9 for c in poly]
            table = list(cells(scaled))
            self.assertEqual(len(table), 176 * 23)
            for i in range(176):
                for z in (Q(0), Q(1, 3), Q(1)):
                    x = (i - 128 + z) / 128
                    error = evaluate(table[23*i:23*i+23], z) - evaluate(scaled, x)
                    self.assertTrue(0 <= error < 23)

    def test_reject_invalid_bias_and_local_terms(self):
        data = witness()
        self.assertEqual((data["n"], data["N"], len(data["prices"])), (9, 361, 438))
        block = data["local"][0]
        block["bias"][0] = 2**500
        with self.assertRaisesRegex(ValueError, "nonpositive pivot"):
            projection(block)
        for arg in ({"N": 362}, {"local": []}, {"prices": [0] * 437}):
            with self.assertRaisesRegex(ValueError, "invalid neighborhood"):
                corrections(dict(data, **arg), None)

    def test_both_checks_and_signs(self):
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "check"
            compile_checker(exe)
            counts = []

            def local(d, values, upper):
                counts.append(triple(exe, d, values, local_cutoff=upper))

            corrections(witness(), local)
            self.assertEqual(len(counts), 2)
            with self.assertRaisesRegex(ValueError, "triple check failed"):
                local(11, [1] * 12**3, cutoff(96))

            # A negative constant passes in the absence of all new charges.
            base = (359, 9, *([0] * 227), *capacities())
            extra = [0] * 72 + list(adaptive()) + [0] * 137 + [2]
            for e in (96, 256):
                extra += [e, 0, 22] + [0] * (176 * 23)

            def check(terms):
                return triple(exe, 2, [-100] * 27, edge=[0] * 5, bisectors=base,
                              neighborhood=terms)

            check(extra)
            # At equal edges of -1/4 the adaptive allowance can be
            # positive. At zero the negative bisector has unit allowance.
            # At 1/2 both ramp terms and the weighted constant are active.
            start = 72 + 144 + 137 + 1
            for index in (75 - 32, 72 + 144 + 37 + 63, start + 1):
                bad = list(extra)
                bad[index] = 1000
                with self.assertRaisesRegex(ValueError, "triple check failed"):
                    check(bad)
            bad = list(extra)
            for i in range(176):
                bad[start + 3 + 23*i] = 1000
            with self.assertRaisesRegex(ValueError, "triple check failed"):
                check(bad)
