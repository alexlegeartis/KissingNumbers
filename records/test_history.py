"""Regression checks for the chronology and race. Run with python3 -m unittest discover -s records."""

import csv
from fractions import Fraction
from io import StringIO
import json
from math import ceil, isqrt
import unittest
from xml.etree import ElementTree

from build import (PROJECT, REBUILT, ROOT, Report, opening, parse_row, reports,
                   repository, score, totals, verify)
from chart import DIMS, draw
from credits import contributor, source_label
from timeline import check_openings, full_csv, literature, reconstruct
from common.published import COHN


def cap_bounds():
    """Lower bound by the reciprocal cap area, evaluated with rational enclosures."""
    scale = 10**20
    # Lower and upper bounds on π. Round sin(π/3) down in the subtracted term.
    pi = 314159265358979323846
    sine = Fraction(isqrt(3 * scale**2), 2 * scale)
    full = [Fraction(pi, scale), Fraction(2)]
    cap = [Fraction(pi + 1, 3 * scale), Fraction(1, 2)]
    for k in range(2, 95):
        full.append((k-1) * full[-2] / k)
        cap.append(((k-1) * cap[-2] - sine**(k-1) / 2) / k)
        if cap[-1] <= 0:
            raise ValueError("Nonpositive cap integral")
        n = ceil(full[-1] / cap[-1])
        d = k + 2
        if n > 2*d*(d-1):
            yield d, n


class ScoringTests(unittest.TestCase):
    def test_only_the_part_above_the_record_counts(self):
        def event(day, who, n, withdrawn=False):
            return Report(25, f"2026-09-{day:02d}", who, n, "test", "", withdrawn)

        # A keeps its early gain when B passes it. Reaching B's score is free.
        rows = score({25: 100}, [
            event(5, "A", 114), event(1, "A", 103), event(2, "B", 114),
            event(6, "A", 115), event(4, "A", 113), event(3, "C", 117, True),
        ])[25]
        self.assertEqual([s.status for s in rows],
                         ["record", "record", "withdrawn", "below", "tie", "record"])
        self.assertEqual([s.added for s in rows], [3, 11, 0, 0, 0, 1])
        self.assertEqual(totals(rows), {"A": 4, "B": 11})

    def test_tables_keep_comparisons_and_claims_separate(self):
        self.assertEqual(parse_row("| 32 | 352 320 | **352 992** | 1.00 |"), (32, 352992))
        self.assertEqual(parse_row("| 25 | 197 056 | Paper | **197,586** | 197 595 |"),
                         (25, 197586))
        self.assertIsNone(parse_row("| 43 | 2,553,792 | **2,911,990*** | — |"))
        self.assertIsNone(parse_row("| 10 | 550 | 549 | +1 |"))


class ArchiveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.start = opening()
        dated = list(reports())
        rows = list(repository(dated))
        cls.history = score(cls.start, [*dated, *rows])
        verify(cls.start, cls.history, rows)
        cls.past = reconstruct(literature())

    def test_complete_chains(self):
        check_openings(self.past, self.start)
        best = {}
        for r in csv.DictReader(StringIO(full_csv(self.past, self.history))):
            d, n = int(r["dimension"]), int(r["count"])
            if d in best:
                self.assertEqual(int(r["previous_best"]), best[d])
                increment = 0 if r["status"] == "withdrawn" else max(0, n - best[d])
                self.assertEqual(int(r["increase"]), increment)
                best[d] += increment
            else:
                self.assertEqual(r["status"], "initial")
                self.assertEqual(r["increase"], "")
                best[d] = n
            self.assertEqual(int(r["best"]), best[d])
        self.assertEqual(set(best), set(range(1, 97)))
        for d in range(1, 97):
            rows = self.history.get(d)
            expected = self.start[d] if d >= 9 else COHN[d]
            self.assertEqual(best[d], rows[-1].best if rows else expected)

    def test_dated_anchors_and_equal_counts(self):
        self.assertEqual([(m.source.when, m.count, m.status) for m in self.past[3][:2]],
                         [("1611", 12, "initial"), ("1694", 12, "tie")])
        for d, earlier, later in [(11, 566, 576), (14, 1484, 1582),
                                  (24, 98256, 196560), (31, 238078, 238350),
                                  (43, 2060399, 2545056), (64, 273935235, 331737984)]:
            numbers = [m.count for m in self.past[d] if m.status == "record"]
            self.assertEqual(numbers.index(earlier) + 1, numbers.index(later))
        self.assertEqual(self.past[47][-1].best, 23766960)
        self.assertEqual(self.past[47][-1].status, "below")

    def test_covering_bound(self):
        source = next(s for s in literature() if s.id == "cap")
        self.assertEqual(list(source.values()), list(cap_bounds()))
        self.assertIn(("1953", 10844172), [(m.source.when, m.count) for m in self.past[96]])

    def test_classical_families(self):
        counts = {s.id: dict(s.values()) for s in literature()}
        self.assertEqual(counts["cross"], {d: 2*d for d in range(5, 97)})
        self.assertEqual(counts["an"], {d: d*(d+1) for d in range(10, 97)})
        self.assertEqual(counts["dn"], {d: 2*d*(d-1) for d in range(10, 97)})
        self.assertEqual(counts["z8"], {d: 2**(d-59) for d in range(90, 97)})

    def test_direct_sums_do_not_use_future_results(self):
        earlier = reconstruct([r for r in literature() if r.when < "2010"])
        self.assertEqual(earlier[80][-1].best, 1368532064)
        self.assertEqual(self.past[80][-1].count, 6218175600 + 240)
        self.assertEqual(self.past[80][-1].source.kind, "sum")
        for d in range(65, 72):
            self.assertGreaterEqual(self.start[d], self.start[64] + COHN[d-64])
        with self.assertRaisesRegex(ValueError, "68D"):
            check_openings(self.past, {68: self.start[64]})

    def test_section_and_code_comparisons(self):
        for d, q in enumerate([10741, 11418, 11792, 12529, 12903, 13685, 14075], 65):
            n = 2**28 + 30828 * 2048 + 16 * q + 2 * d
            layers = [m for m in self.past[d] if m.source.id.startswith("sqs")]
            self.assertEqual([m.count for m in layers], [n])
            if d != 71:
                self.assertEqual(self.start[d], n)
        self.assertEqual(self.start[71], 2603658750)
        match = self.history[71][0]
        self.assertEqual((match.status, match.added), ("tie", 0))
        self.assertEqual(self.history[71][1].added, 19920186)
        self.assertEqual(self.start[46] * 1931424768000, 23775066324172800000)

    def test_caught_up_counts(self):
        for d, n in [(25, 197600), (26, 201236), (27, 210108), (28, 225072), (32, 431840)]:
            claims = [s for s in self.history[d] if s.report.count == n]
            self.assertEqual([s.status for s in claims], ["record", "tie"])
            self.assertEqual(claims[1].report.credit, PROJECT)
            self.assertEqual(claims[1].added, 0)
        for d, n, delta in [(25, 197601, 1), (29, 232936, 4), (30, 249860, 4), (32, 431848, 8)]:
            self.assertEqual([s.added for s in self.history[d] if s.report.count == n], [delta])

    def test_contributions_precede_adoption(self):
        steps = [s for rows in self.history.values() for s in rows
                 if s.report.reference in {"PR #1", "PR #6", "PR #6 update", "By Replay"}]
        self.assertEqual(totals(steps)["Ben Lindow"], 57)
        self.assertEqual(totals(steps)["Joshua Smandych"], 2865)
        self.assertEqual(totals(steps)["Smart + ERS"], 12755)
        self.assertEqual([s.added for s in self.history[27]
                          if s.report.count in (201553, 201557)], [0, 0])

    def test_same_day_revisions(self):
        revisions = [s for s in self.history[35] if "LoopOPT" in s.report.credit]
        self.assertEqual([(s.report.count, s.before, s.added) for s in revisions[:3]],
                         [(481996, 481100, 896), (482140, 482028, 112), (482204, 486564, 0)])

    def test_corrected_bounds(self):
        self.assertEqual(self.start[96], 141736018112)
        self.assertEqual(next(s.added for s in self.history[96] if s.added), 426344448)
        self.assertEqual([(s.status, s.added) for s in self.history[60]
                          if s.report.count in (58664259, 58664184)], [("withdrawn", 0), ("record", 462)])
        for row in json.loads((ROOT / REBUILT).read_text()):
            steps = self.history[row["dimension"]]
            self.assertEqual([s.status for s in steps if s.report.count == row["withdrawn"]],
                             ["withdrawn"])
            rebuilt = next(s for s in steps if s.report.count == row["lower_bound"])
            self.assertEqual((rebuilt.before, rebuilt.added), (row["comparison"], row["gain"]))

    def test_figure_ranks_proportional_gains(self):
        doc = ElementTree.fromstring(draw(self.start, self.history, "test", PROJECT))
        text = [el.text for el in doc.findall("{*}g/{*}text")]
        self.assertFalse(any(t.startswith("Other credits") for t in text))
        for d in DIMS:
            for step in self.history[d]:
                if step.added:
                    self.assertIn(source_label(contributor(step.report.credit)), text)
        for d in DIMS:
            best = self.history[d][-1].best if self.history[d] else self.start[d]
            self.assertIn(f"{best:,}", text)
        relative = {d: sum(s.added for s in self.history[d]) / self.start[d] for d in DIMS}
        order = sorted(DIMS, key=relative.get, reverse=True)[:5]
        start = text.index("Largest gains by dimension") + 1
        self.assertEqual(text[start:start+10],
                         [v for d in order for v in (f"{d}D", f"+{relative[d]:.2%}")])


if __name__ == "__main__":
    unittest.main()
