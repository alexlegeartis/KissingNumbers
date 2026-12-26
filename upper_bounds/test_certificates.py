"""Small exact controls for the continuous three-point proof reader."""

import json
import re
import tempfile
import unittest
from decimal import Decimal
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, factorial
from pathlib import Path

from .__main__ import HERE, compile_checker, triple
from .bounds import capacity, lower, pairbound, root, root_power
from .kernel import build, cube, direct, extra, increment, pd


def evaluate(S, D, d, X):
    return sum(
        c * product_power(X, k) for c, k in zip(S, product(range(d + 1), repeat=3))
    ) / Q(D)


def product_power(x, e):
    return x[0] ** e[0] * x[1] ** e[1] * x[2] ** e[2]


class HarmonicTests(unittest.TestCase):
    def test_table(self):
        refs = json.loads((HERE / "reference.json").read_text())
        data = (HERE / "certificates.json").read_text()
        certs = json.loads(data)
        self.assertEqual(
            set(refs), {"16", "20", "21", "22", "23", *(str(i) for i in range(25, 49))}
        )
        self.assertEqual(set(certs), set(refs))
        readme = (HERE.parent / "README.md").read_text(encoding="utf-8")
        snapshot = json.loads((HERE.parent / "common/cohn_20261225.json").read_text())
        cohn = {x["dimension"]: x for x in snapshot["bounds"]}
        later = json.loads((HERE / "cohn_20261226.json").read_text())
        current = {row["dimension"]: row for row in later["bounds"]}
        lower = {}
        for line in readme.splitlines():
            fields = [c.strip() for c in line.strip("|").split("|")]
            if len(fields) == 10 and fields[0].isdigit():
                lower[int(fields[0])] = int("".join(fields[3].strip("*").split()))

        section = readme.split("## Unrestricted records\n", 1)[1].split("\n## ", 1)[0]
        rows = [s for s in section.splitlines() if s.startswith("| ")][1:]
        self.assertEqual(len(rows), len(certs))
        for n, line in zip(sorted(map(int, certs)), rows):
            dim, low, old, new, delta, gain, gap, method = (
                c.strip() for c in line.strip("|").split("|")
            )
            self.assertEqual(dim, str(n))
            row = certs[dim]
            L = max(lower.get(n, 0), cohn[n]["lower_bound"])
            U = refs[dim]["upper"]
            B = row["N"] - 1
            self.assertEqual(L, current[n]["lower"])
            self.assertLessEqual(L, B)
            self.assertLess(B, U)
            self.assertEqual(U, cohn[n]["upper_bound"])
            self.assertTrue(low.startswith(f"[{L:,}]("))
            self.assertTrue(old.startswith(f"{U:,}<br>[Chance Kremer]("))
            if n in (18, 19, 23):
                self.assertIn(
                    "[Qiyuan Gu](https://doi.org/10.5281/zenodo.25225801)", old
                )
            self.assertEqual(new, f"**{B:,}**")
            self.assertEqual(delta, f"{U-B:,}")
            self.assertEqual(gain, f"{Decimal(100)*(U-B)/U:.6f}%")
            self.assertEqual(gap, f"{Decimal(100)*(U-B)/(U-L):.6f}%")

            link = re.fullmatch(
                r"\[([^]]+)\]\(upper_bounds/certificates\.json#L(\d+)-L(\d+)\)", method
            )
            self.assertIsNotNone(link)
            label, start, end = link.groups()
            if "blocks" in row:
                self.assertEqual(label, "Full blocks")
                self.assertTrue((HERE / row["blocks"]).is_file())
            else:
                self.assertEqual("Rank-one" in label, bool(row["extras"]))
                self.assertEqual("caps" in label, bool(row["caps"]))
            excerpt = "".join(data.splitlines()[int(start) - 1 : int(end)]).rstrip(",")
            self.assertEqual(json.loads("{" + excerpt + "}"), {dim: row})

    def test_dated_comparisons(self):
        old = json.loads((HERE.parent / "common/cohn_20261225.json").read_text())
        updated = json.loads((HERE / "cohn_20261226.json").read_text())
        certs = json.loads((HERE / "certificates.json").read_text())
        credit = updated["repository_reference"]["number"]
        first = updated["upper_bounds_credited_to_this_repository"]
        self.assertEqual(first, [16, 23, *range(25, 49)])
        self.assertEqual(
            [r["dimension"] for r in updated["bounds"]], list(range(1, 49))
        )
        for prior, row in zip(old["bounds"], updated["bounds"], strict=True):
            n = row["dimension"]
            self.assertEqual(n, prior["dimension"])
            self.assertLessEqual(row["lower"], row["upper"])
            if n in first:
                self.assertIn(credit, row["references"])
                self.assertEqual(row["upper"], certs[str(n)]["N"] - 1)
            else:
                self.assertEqual(row["upper"], prior["upper_bound"])

    def test_power_blocks(self):
        # Direct expansion for d=2. Check both orientations of each mixed term.
        blocks = [[[4, 1, -2], [6, 2], [3]], [[5, 1], [4]], [[2]]]
        S, D = direct(16, blocks, 8)

        def value(u, v, t):
            z = t - u * v
            q2 = (15 * z * z - (1 - u * u) * (1 - v * v)) / 14
            return (
                4
                + u
                + v
                - 2 * (u * u + v * v)
                + 6 * u * v
                + 2 * u * v * (u + v)
                + 3 * u * u * v * v
                + z * (5 + u + v + 4 * u * v)
                + 2 * q2
            ) / 8

        X = [Q(-1, 4), Q(1, 7), Q(1, 2)]
        self.assertEqual(
            evaluate(S, D, 2, X), sum(value(*p) for p in permutations(X)) / 6
        )
        with self.assertRaises(ValueError):
            direct(16, [[[1, 2], [1]], [[1]]], 8)
        with self.assertRaises(ValueError):
            direct(16, [[[1], [1]], [[1]]], 8)
        zeros = [0] * 27
        self.assertEqual(root_power(zeros, 1, 2, [Q(3, 8)], Q(-3, 8)), zeros)

    def test_recurrence(self):
        # Independent forward recurrence at one triple. All G matrices
        # are I + J to exercise the off-diagonal convention.
        n = 9
        d = 5

        def block(k, m):
            return dict(
                k=k,
                entries=[
                    [["0x1p0", "0x1p0" if i == j else "0x0p0"] for j in range(m)]
                    for i in range(m)
                ],
            )

        S, D, K = build(n, [block(k, d + 1 - k) for k in range(d + 1)])
        S, D = increment(S, D, d, extra(n, [(3, 1, -6, Q(5, 4))]))

        def C(r, l, u):
            return sum(
                Q(comb(l - j, j))
                * Q((-1) ** j)
                * u ** (l - 2 * j)
                * Q(rising(r, l - j), 2**j * factorial(l - j))
                for j in range(l // 2 + 1)
            )

        def rising(r, k):
            ans = 1
            for j in range(k):
                ans *= r - 2 + 2 * j
            return ans

        def W(u, v, t):
            f = Q(0)
            H = [1, t - u * v]
            for k in range(1, d):
                H.append(
                    (
                        (n - 3 + 2 * k) * (t - u * v) * H[k]
                        - k * (1 - u * u) * (1 - v * v) * H[k - 1]
                    )
                    / (n - 3 + k)
                )
            for k in range(d + 1):
                P = [C(n + 2 * k, j, u) for j in range(d + 1 - k)]
                B = [C(n + 2 * k, j, v) for j in range(d + 1 - k)]
                f += H[k] * (sum(P) * sum(B) + sum(x * y for x, y in zip(P, B)))
            return f + Q(5, 4) * (1 - 6 * u) * (1 - 6 * v) * H[3]

        X = [Q(-3, 4), Q(-1, 3), Q(2, 5)]
        ref = sum(W(*x) for x in permutations(X)) / 6
        self.assertEqual(evaluate(S, D, d, X), ref)
        self.assertEqual(Q(sum(S), D), sum(map(sum, K)))
        B, L = cube(S, D, d)

        def basis(x):
            y = (1 + x) * Q(2, 3)
            return [comb(d, j) * y**j * (1 - y) ** (d - j) for j in range(d + 1)]

        self.assertEqual(
            sum(t * i * j * k for t, (i, j, k) in zip(B, product(*map(basis, X)))) / L,
            ref,
        )

    def test_rejections(self):
        with self.assertRaises(ValueError):
            pd([[1, 3], [3, 1]])
        with self.assertRaises(ValueError):
            pd([[1, 0], [1, 1]])
        with self.assertRaises(ValueError):
            extra(5, [(1, 0, 1, Q(-1))])
        with self.assertRaises(ValueError):
            lower([[Q(1), Q(0)], [Q(0), Q(2)]], [Q(-1)], 4, [])
        self.assertEqual(
            lower([[Q(1), Q(0)], [Q(0), Q(2)]], [Q(-1)], 4, [1]), 16 - Q(1, 8)
        )
        with self.assertRaises(ValueError):
            lower([[Q(1)]], [Q(-1)], 4, [])

    def test_caps(self):
        self.assertEqual(capacity(45, Q(867, 1000)), 1)
        h = Q(2, 3)
        # s=1/10 in 47 dimensions, so the cubic gives
        # floor(47 * (9/10) * (2 + 48/10) / (1 - 47/100)).
        self.assertEqual(capacity(48, h), 542)
        p = [Q(0), Q(-1)]
        self.assertTrue(h <= pairbound(p, [(h, Q(1))]) < h + Q(1, 10**15))
        with self.assertRaises(ValueError):
            pairbound(p, [(h, Q(-1))])
        with self.assertRaises(ValueError):
            capacity(48, Q(1, 2))

    def test_boundary_multiplier(self):
        # -det of the 3x3 Gram matrix. Its Bernstein coefficients on the
        # full cube include positive values. One multiplier suffices.
        S = [0] * 27
        S[0] = -1
        S[13] = -2
        for k in (2, 6, 18):
            S[k] = 1
        T, R = cube(S, 1, 2)
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "check"
            compile_checker(exe)
            # Exact multiple, avoiding any upward shift at det=0.
            self.assertIn(
                "boxes=1 multipliers=1", triple(exe, 2, [x << 100 for x in T])
            )
            with self.assertRaises(ValueError):
                triple(exe, 2, root(T, R, 5, 2, [], Q(1, 100)))
            with self.assertRaises(ValueError):
                triple(exe, 2, [0] * 26 + [1])
            with self.assertRaises(ValueError):
                triple(exe, 2, [1 << 126] * 27)
