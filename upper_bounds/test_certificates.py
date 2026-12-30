"""Small exact controls for the continuous three-point proof reader."""

import hashlib
import json
import lzma
import re
import tempfile
import unittest
from decimal import Decimal
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, factorial
from pathlib import Path

from .coupled import coupled, diagonal
from .wedges import count, nonpositive, price
from .__main__ import HERE, compile_checker, read_adaptive, read_bisectors, read_edges, read_refined, triple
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
            set(refs), {"16", "19", "20", "21", "22", "23", *(str(i) for i in range(25, 49))}
        )
        self.assertEqual(set(certs), set(refs))
        updated = (HERE / "extension.json").read_text()
        extension = read_edges(certs)
        bisectors = read_bisectors(certs)
        adaptive = read_adaptive(extension | bisectors)
        refined = read_refined(extension)
        certs.update(extension | bisectors | adaptive | refined)
        self.assertEqual(certs["9"]["N"] - 1, 360)
        self.assertEqual(set(certs), {str(n) for n in range(9, 49) if n != 24})
        from common.readme_bounds import project_rows
        from .__main__ import current as current_certificates, read_bands
        published = project_rows(upper=True)
        latest = current_certificates(certs | read_bands())
        for dimension in certs:
            self.assertEqual(published[int(dimension)][0], latest[dimension]["N"] - 1)
        readme = (HERE.parent / "RELEASE_COMPARISONS.md").read_text(encoding="utf-8")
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
            U = refs[dim]["upper"] if dim in refs else current[n]["upper"]
            B = row["N"] - 1
            self.assertEqual(L, max(lower.get(n, 0), current[n]["lower"]))
            if L > current[n]["lower"]:
                self.assertIn("](verifications/improved/", low)
                self.assertTrue((HERE.parent / low.split("](")[1][:-1]).is_dir())
            if n in (9, 10, 11, 12):
                U = {9: 361, 10: 550, 11: 865, 12: 1347}[n]
            self.assertLessEqual(L, B)
            self.assertLess(B, U)
            if n not in (9, 10, 11, 12):
                self.assertEqual(U, cohn[n]["upper_bound"])
            self.assertTrue(low.startswith(f"[{L:,}]("))
            if n in (9, 10):
                self.assertTrue(old.endswith("/kissing-upper-bounds/wave5)"))
                self.assertTrue(old.startswith(f"{U}<br>[Chance Kremer]("))
            elif n in (11, 12):
                self.assertEqual(old, f"{U:,}<br>[Qiyuan Gu](https://doi.org/10.5281/zenodo.25225801)")
            else:
                self.assertTrue(old.startswith(f"{U:,}<br>[Chance Kremer]("))
            if n in (18, 19, 23):
                self.assertIn(
                    "[Qiyuan Gu](https://doi.org/10.5281/zenodo.25225801)", old
                )
            self.assertEqual(new, f"**{B:,}**")
            self.assertEqual(delta, f"{U-B:,}")
            self.assertEqual(gain, f"{Decimal(100)*(U-B)/U:.6f}%")
            self.assertEqual(gap, f"{Decimal(100)*(U-B)/(U-L):.6f}%")

            filename = "extension" if dim in extension else "certificates"
            if dim in bisectors:
                filename = "bisectors"
            if dim in adaptive:
                filename = "adaptive"
            if dim in refined:
                filename = "refined"
            link = re.fullmatch(
                rf"\[([^]]+)\]\(upper_bounds/{filename}\.json#L(\d+)-L(\d+)\)", method
            )
            self.assertIsNotNone(link)
            label, start, end = link.groups()
            if "blocks" in row:
                expected = "Coupled edges" if dim in extension else "Full blocks"
                if dim in bisectors:
                    expected = "Projected neighborhoods" if n == 9 else "Bisectors"
                if dim in adaptive:
                    expected = "Adaptive bisectors"
                if dim in refined:
                    expected = "Refined edges"
                self.assertEqual(label, expected)
                self.assertTrue((HERE / row["blocks"]).is_file())
            else:
                self.assertEqual("Rank-one" in label, bool(row["extras"]))
                self.assertEqual("caps" in label, bool(row["caps"]))
            source = updated if dim in extension else data
            if dim in bisectors:
                source = (HERE / "bisectors.json").read_text()
            if dim in adaptive:
                source = (HERE / "adaptive.json").read_text()
            if dim in refined:
                source = (HERE / "refined.json").read_text()
            excerpt = "".join(source.splitlines()[int(start) - 1 : int(end)]).rstrip(",")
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
                latest = certs[str(n)]
                initial = latest.get("initial", latest)
                self.assertEqual(row["upper"], initial["N"] - 1)
                if "initial" in latest:
                    self.assertLess(latest["N"], initial["N"])
            else:
                self.assertEqual(row["upper"], prior["upper_bound"])

    def test_second_december_26_snapshot(self):
        later = json.loads((HERE / "cohn_20261226_2121.json").read_text())
        credit = later["repository_reference"]["number"]
        dimensions = later["upper_bounds_credited_to_this_repository"]
        self.assertEqual(dimensions, [*range(16, 24), *range(25, 49)])
        certs = json.loads((HERE / "certificates.json").read_text())
        current = certs | read_edges(certs) | read_bisectors(certs)
        current.update(read_adaptive(current))
        refined = read_refined(current)
        self.assertEqual([r["dimension"] for r in later["bounds"]], list(range(1, 49)))
        for row in later["bounds"]:
            n = row["dimension"]
            self.assertLessEqual(row["lower"], row["upper"])
            if n in dimensions:
                self.assertEqual(row["references"][-1], credit)
            if str(n) not in current:
                continue
            bound = current[str(n)]["N"] - 1
            if n <= 23:
                self.assertLess(bound, row["upper"])
                if n == 16:
                    self.assertEqual(row["upper"], certs["16"]["N"] - 1)
            else:
                self.assertEqual(bound, row["upper"])
                self.assertLess(refined[str(n)]["N"] - 1, bound)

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
        # No pole contributions survive in the coupled diagonal.
        u = diagonal(16, blocks, 8, S, D, [Q(2), Q(0), Q(0), Q(0)], 7)
        for t in X + [Q(-1), Q(1)]:
            self.assertEqual(
                sum(c * t**i for i, c in enumerate(u)), 14 * t + value(t, t, 1)
            )

        # Test all factors of the normalized polynomial at a legal triangle.
        m = 7
        Y = [[[x << 229 for x in row] for row in block] for block in blocks]
        data = dict(n=16, N=m + 1, Y=Y, b=[2 << 232, 0, 0, 0], bits=232)
        volume, axis, bits, margin = coupled(16, m + 1, data)

        def bern(t, d):
            z = (t + 1) * Q(2, 3)
            return [comb(d, i) * z**i * (1 - z) ** (d - i) for i in range(d + 1)]

        weights = product(*(bern(x, 2) for x in X))
        total = sum(v * a * b * c for v, (a, b, c) in zip(volume, weights))
        total += sum(v * a for t in X for v, a in zip(axis, bern(t, 4)))
        volume_term = sum(value(*p) for p in permutations(X)) * Q(m - 1, 6 * m)
        edge_term = sum(value(t, t, 1) / m + 2 * t for t in X) / 3
        exact = volume_term + edge_term + Q(2, m) + margin
        self.assertTrue(0 <= total - (1 << bits) * exact < 4)
        with self.assertRaises(ValueError):
            coupled(16, m + 1, dict(data, b=[-1, 0, 0, 0]))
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

    def test_exceptional_triple(self):
        # Direct recurrence at an admissible point, independent of cube conversion.
        entry = json.loads((HERE / "certificates.json").read_text())["48"]
        previous = entry["previous"]
        raw = lzma.decompress((HERE / previous["blocks"]).read_bytes())
        self.assertEqual(hashlib.sha256(raw).hexdigest(), previous["sha256"])
        data = json.loads(raw)
        self.assertEqual(data["N"], previous["N"])
        self.assertLess(entry["N"], previous["N"])
        self.assertLess(previous["N"], entry["initial"]["N"])
        n, N, Y = data["n"], data["N"], data["Y"]
        den = 1 << data["bits"]
        u, v, t = Q(-19, 40), Q(-3, 40), Q(1, 2)
        self.assertEqual(1 + 2*u*v*t - u*u - v*v - t*t, Q(887, 1600))

        def poly(row, x):
            s = 0
            for c in reversed(row):
                s = s*x + c
            return s

        def kernel(a, b, c):
            p = c - a*b
            r = (1 - a*a) * (1 - b*b)
            q = [Q(1), p]
            for k in range(1, len(Y) - 1):
                q.append(((n-3+2*k)*p*q[-1] - k*r*q[-2]) / (n-3+k))
            return sum(
                q[k] * (a*b)**i * (poly(row, a) + poly(row, b) - row[0])
                for k, block in enumerate(Y)
                for i, row in enumerate(block)
            )

        S = (kernel(u, v, t) + kernel(v, t, u) + kernel(t, u, v)) / 3
        H = sum(poly(data["H"], x) for x in (u, v, t)) / 3
        m = (N-1)*(N-2)
        scaled = (S + H + data["beta"]) * m / den
        self.assertEqual(scaled // 1, 835051148)
        self.assertGreater(scaled, 835051148)
        rules = data["wedges"]["rules"]
        allowance = next(Q(w) for h, s, r, w in rules if (h, s) == ("29/64", "255/512"))
        self.assertEqual(m * allowance, 10**9)
        self.assertLess(scaled, m * allowance)

    def test_wedges(self):
        # The degree-one LP 1 + 8t works at height 3/4 (projected q=-1/7).
        a = [8 << 44]
        self.assertEqual(count(48, Q(3, 4), a), 10)
        nonpositive([Q(-1, 9), Q(-2, 3), Q(-1)], Q(1, 3))
        with self.assertRaises(ValueError):
            nonpositive([Q(1, 100), Q(0), Q(-1)], Q(1, 3))
        with self.assertRaises(ValueError):
            count(48, Q(3, 4), [6 << 44])
        with self.assertRaises(ValueError):
            count(48, Q(3, 4), [-1])
        w = {"polynomials": {"3/4": a}, "rules": [["3/4", 0, 0, "1/8"]]}
        self.assertEqual(price(48, 12, w)[0], Q(300, 8))
        for bad in [["3/8", 0, 0, 1], [0, 0, 0, 1], ["3/4", 0, 0, -1]]:
            with self.assertRaises(ValueError):
                price(48, 12, dict(w, rules=[bad]))

    def test_caps(self):
        # The 43D charge uses q = -41/87, hence at most three points.
        self.assertEqual(capacity(43, Q(13, 16)), 3)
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
            # r_i = i(4-i) has degree-4 Bernstein value 12t(1-t).
            # Its peak is 3. Endpoints alone miss the interior violation.
            axis = [0, 3, 4, 3, 0]
            self.assertIn("PASS", triple(exe, 2, [-1000] * 27, edge=[100*x for x in axis]))
            with self.assertRaises(ValueError):
                triple(exe, 2, [-800] * 27, edge=[100*x for x in axis])
            with self.assertRaises(ValueError):
                triple(exe, 2, [0] * 27, edge=axis[:-1])
            with self.assertRaises(ValueError):
                triple(exe, 2, [0] * 27, edge=[-(1 << 114)] * 5)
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
            # At least two large coordinates are required. The far corner
            # and the edge with only one large coordinate remain forbidden.
            rules = [(0, 1 << 30, 1 << 30, Q(1))]
            # 4(u+v+t)-5 is positive only if all three coordinates exceed
            # 1/4. The maximum is 1, exactly the allowed dyadic amount.
            edge = [(3 * sum(ii) - 17) << 64 for ii in product(range(3), repeat=3)]
            self.assertIn("PASS", triple(exe, 2, edge, rules, 64))
            with self.assertRaises(ValueError):
                triple(exe, 2, edge, [(0, 1 << 30, 1 << 30, Q(1, 2))], 64)
            for i in (0, 2):
                bad = [0] * 27
                for j, indices in enumerate(product(range(3), repeat=3)):
                    if sorted(indices) == [0, 0, i]:
                        bad[j] = 4
                with self.assertRaises(ValueError):
                    triple(exe, 2, bad, rules, 2)
