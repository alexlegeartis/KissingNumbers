"""Independent exact controls for the projected bounds and the all-degree comparison."""

import csv
import hashlib
import json
import lzma
import unittest
from fractions import Fraction as R
from math import comb

from .__main__ import (
    EXT,
    NINE,
    RUN,
    band_archive,
    check_band,
    check_direct,
    current,
    ADDITIONAL_PRIORS,
    read_adaptive,
    read_bands,
    read_bisectors,
    read_edges,
    read_refined,
)
from .bands import SCALE, evaluate, ordinates, peak, stationary, upper
from .bands import intersection_capacity, projected_capacity, residual_bound
from .cap_polynomials import basis, capacity, kernel, value
from .two_point import U, tail, verify


class ExtensionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = read_bands()

    def test_adaptive_index(self):
        certs = json.loads((RUN / "certificates.json").read_text())
        previous = read_edges(certs) | read_bisectors(certs)
        rows = read_adaptive(previous)
        self.assertEqual(set(rows), {str(n) for n in range(10, 24)})
        for key, row in rows.items():
            self.assertLess(row["N"], previous[key]["N"])
            with self.assertRaisesRegex(ValueError, "invalid adaptive"):
                read_adaptive(previous | {key: row})
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                check_direct(int(key), {"upper": row["N"]}, dict(row, sha256=""), None)

    def test_refined_index(self):
        certs = json.loads((RUN / "certificates.json").read_text())
        previous = read_edges(certs) | read_bisectors(certs)
        rows = read_refined(previous)
        self.assertEqual(set(rows), {str(n) for n in range(25, 49)})
        text = (RUN / "REFINED.md").read_text(encoding="utf-8")
        table = {}
        for line in text.splitlines():
            if line.startswith("| ") and line.split("|")[1].strip().isdigit():
                values = [int(x.strip().replace(",", "").replace("*", ""))
                          for x in line.split("|")[1:6]]
                self.assertNotIn(values[0], table)
                table[values[0]] = values[1:]
        self.assertEqual(set(table), set(range(25, 49)))
        for key, row in rows.items():
            self.assertLess(row["N"], previous[key]["N"])
            old, new = previous[key]["N"] - 1, row["N"] - 1
            self.assertEqual(table[int(key)], [old, new + 1, new, old - new])
            raw = lzma.decompress((NINE / row["blocks"]).read_bytes())
            self.assertEqual(hashlib.sha256(raw).hexdigest(), row["sha256"])
            self.assertEqual(len(json.loads(raw)["Y"]), 37)
            with self.assertRaisesRegex(ValueError, "invalid refined"):
                read_refined(previous | {key: row})
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                check_direct(int(key), {"upper": row["N"]}, dict(row, sha256=""), None)

    def test_tables(self):
        text = (RUN / "EXTENDED.md").read_text(encoding="utf-8")
        rows = {}
        for line in text.splitlines():
            if line.startswith("| ") and line.split("|")[1].strip().isdigit():
                nums = [
                    int(x.strip().replace(",", "")) for x in line.strip("|").split("|")
                ]
                self.assertNotIn(nums[0], rows)
                rows[nums[0]] = nums[1:]
        certs = json.loads((RUN / "certificates.json").read_text())
        edges = read_edges(certs) | read_bisectors(certs)
        edges.update(read_adaptive(edges))
        edges.update(read_refined(edges))
        latest = current(edges | self.rows)
        self.assertEqual(set(rows), set(range(9, 97)) - {24})
        for key, row in (certs | edges).items():
            n = int(key)
            prior = (certs[key]["N"] - 1 if key in certs else ADDITIONAL_PRIORS[key])
            bound = latest[key]["N"] - 1
            self.assertEqual(rows[n], [prior, bound, prior - bound])
            if key in edges:
                directory = NINE if row["blocks"].startswith(("neighbors_", "refined_")) else EXT
                raw = lzma.decompress((directory / row["blocks"]).read_bytes())
                data = json.loads(raw)
                self.assertEqual((data["n"], data["N"]), (n, row["N"]))
        for key, row in self.rows.items():
            n = int(key)
            bound, lp = check_band(n, latest[key])
            self.assertEqual(rows[n], [lp, bound, lp - bound])

    def test_csv(self):
        with (RUN / "bounds_9_96.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(
            [int(row["dimension"]) for row in rows], sorted(set(range(9, 97)) - {24})
        )
        certs = json.loads((RUN / "certificates.json").read_text())
        certs.update(read_edges(certs) | read_bisectors(certs))
        certs.update(read_adaptive(certs))
        certs.update(read_refined(certs))
        certs = current(certs | self.rows)
        refs = json.loads((RUN / "reference.json").read_text())
        for row in rows:
            key = row["dimension"]
            n = int(key)
            bound = int(row["upper"])
            if n <= 48:
                self.assertEqual(bound, certs[key]["N"] - 1)
                expected = "reused_25_48.json" if "original_N" in certs[key] else certs[key]["blocks"]
                self.assertEqual(row["evidence"], expected)
                prior = refs[key]["upper"] if key in refs else ADDITIONAL_PRIORS[key]
                self.assertEqual(
                    row["comparison"],
                    {9: "Kremer_Wave_5", 10: "Kremer_Wave_5", 11: "Gu_2026", 12: "Gu_2026"}.get(
                        n, "Cohn_2026_12_25"
                    ),
                )
            else:
                self.assertEqual(bound, certs[key]["upper"])
                self.assertEqual(row["evidence"], "ranked_49_96.json")
                prior = self.rows[key]["lp"]
                self.assertEqual(row["comparison"], "optimal_two_point_LP_floor")
            self.assertEqual(int(row["previous_upper"]), prior)
            self.assertEqual(int(row["decrease"]), prior - bound)

    def test_projected_archive(self):
        old = read_bands(earlier=True)
        self.assertEqual(self.rows.keys(), old.keys())
        for key, row in self.rows.items():
            self.assertLess(row["upper"], old[key]["upper"])
            self.assertIn("mass", row)
            for name in ("lp", "dual", "nodes", "weights"):
                self.assertEqual(row[name], old[key][name])
        self.assertEqual(check_band(72, old["72"])[0], 2545570257244)
        with self.assertRaisesRegex(ValueError, "hash mismatch"):
            band_archive(NINE / "projected_49_96.json.xz", "")
        with self.assertRaisesRegex(ValueError, "hash mismatch"):
            band_archive(NINE / "layered_49_96.json.xz", "")
        with self.assertRaisesRegex(ValueError, "squared-height"):
            evaluate(90, dict(self.rows["90"], mass=-1))

    def test_projection_limits(self):
        # The strict rank bound fails at q=0 (orthoplex in dimension 48).
        self.assertEqual(projected_capacity(49, R(1, 2)), 96)
        self.assertEqual(projected_capacity(49, R(501, 1000)), 49)
        self.assertEqual(projected_capacity(49, R(9, 16)), 8)
        self.assertEqual(intersection_capacity(49, R(499, 1000), R(1, 2)), 47609)
        self.assertEqual(intersection_capacity(49, R(49, 100), R(-1, 4)), 3)
        # For a wide band keep the original projection.
        a = R(451, 1000)
        self.assertEqual(intersection_capacity(49, a, R(1, 2)), capacity(49, 4*a*a/3))

    def test_global_allowance(self):
        # Multiple tied breakpoints, an uncapped piece and an excess above 1.
        pairs = [(R(1, 20), None), (R(1, 10), 80), (R(1, 10), 60),
                 (R(1, 5), 10), (R(3, 2), 1)]
        rows = [(0, 0, v, k) for v, k in pairs]

        def direct(e):
            excess = sum(k * (v - e) for v, k in pairs if v > e)
            return (100 + excess - e) / (1 - e)

        self.assertEqual(residual_bound(100, rows, False), direct(R(1, 20)))
        self.assertEqual(residual_bound(100, rows, True), direct(R(1, 10)))
        with self.assertRaisesRegex(ValueError, "residual"):
            residual_bound(100, [(0, 0, R(1), None)], True)

    def test_projection_table(self):
        old = read_bands(earlier=True)
        projected = read_bands(before_layers=True)
        self.check_comparison("PROJECTED.md", old, projected)
        self.check_comparison("LAYERS.md", projected, self.rows)
        self.assertEqual(
            {int(k) for k, row in self.rows.items() if row["upper"] == projected[k]["upper"]},
            {49, 72, 75},
        )

    def check_comparison(self, name, old, new):
        text = (RUN / name).read_text(encoding="utf-8")
        table = []
        for line in text.splitlines():
            if line.startswith("| ") and line.split("|")[1].strip().isdigit():
                table.append([int(x.replace(",", "")) for x in line.strip("|").split("|")])
        expected = []
        for n in range(49, 97):
            a, b = old[str(n)]["upper"], new[str(n)]["upper"]
            expected.append([n, a, b, a - b])
        self.assertEqual(table, expected)

    def test_bernstein(self):
        p = [R(5, 6), R(1, 7), R(-3, 5), R(1, 2)]
        a, b = R(-4, 5), R(1, 2)
        r, den = ordinates(p, a, b, 7)
        for t in (R(0), R(1, 17), R(2, 3), R(1)):
            y = sum(comb(7, k) * t**k * (1 - t) ** (7 - k) * v for k, v in enumerate(r))
            self.assertEqual(y / den, value(p, a + (b - a) * t))
        # A critical point exactly on the first split must be retained.
        p = [R(15, 16), R(-1, 2), R(-1)]
        found = stationary(p)
        self.assertTrue(
            any(left <= R(-1, 4) <= right and v >= 1 for left, right, v in found)
        )
        self.assertEqual(stationary([R(1), R(1)]), [])
        self.assertEqual(stationary([R(1)]), [])
        # Non-dyadic maximum. An upper enclosure may never round down.
        b = upper([R(0), R(2), R(-3)], R(0), R(1, 2), 3)
        self.assertTrue(R(1, 3) <= peak(b) <= R(1, 3) + R(1 << 28, SCALE))

    def test_caps(self):
        self.assertEqual(capacity(49, R(9, 16)), 8)
        self.assertEqual(capacity(49, R(1, 2)), 96)
        self.assertEqual(capacity(96, R(7, 8)), 1)
        for degree in (5, 6):
            q = R(1, 5)
            c = kernel(48, q, degree)
            for x in (R(-1), R(-2, 3), R(0), q):
                y = sum(k * value(z, x) for k, z in zip(c, basis(48, degree)))
                self.assertLessEqual(y, 0)
                if x == q or (degree == 6 and x == -1):
                    self.assertEqual(y, 0)

    def test_moments(self):
        # E[Z^4]=3/(48*50) for n=49. Test the strict cutoff.
        self.assertTrue(tail(49, 2, [0], [799 * U]))
        self.assertFalse(tail(49, 2, [0], [800 * U]))
        self.assertFalse(tail(49, 64, [-U], [U]))

    def test_rejections(self):
        row = self.rows["72"]
        with self.assertRaises(ValueError):
            evaluate(72, dict(row, f=[1 << 108, -1]))
        with self.assertRaises(ValueError):
            evaluate(72, dict(row, caps=[["3/5", "4/5", 1]]))
        a, M, Q, ends = row["band"]
        with self.assertRaises(ValueError):
            evaluate(72, dict(row, band=[a, M, Q, []]))
        with self.assertRaises(ValueError):
            evaluate(72, dict(row, band=[a, M, [-1], ends]))
        with self.assertRaises(ValueError):
            check_band(72, dict(row, upper=row["upper"] - 1))
        with self.assertRaises(ValueError):
            verify(72, dict(row, dual=[1, row["lp"] - 1]))
        with self.assertRaises(ValueError):
            verify(72, dict(row, nodes=[-U], weights=[row["lp"] * U]))
        with self.assertRaisesRegex(ValueError, "negative harmonic"):
            verify(72, dict(row, nodes=[-U // 4], weights=[row["lp"] * U]))
        certs = json.loads((RUN / "certificates.json").read_text())
        edge = read_edges(certs)["48"]
        with self.assertRaisesRegex(ValueError, "hash"):
            check_direct(
                48, {"upper": certs["48"]["N"] - 1}, dict(edge, sha256=""), None
            )
