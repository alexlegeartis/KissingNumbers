"""Cross-check the upper history against integer landmarks and the release archive."""

from collections import Counter
import csv
from fractions import Fraction
from io import StringIO
import unittest
from xml.etree import ElementTree

from build import GITHUB, MSK, PROJECT, git
from timeline import DIMENSIONS, HERE, Source
import upper
from upper_math import geometry, levenshtein, simplex


class FormulaTests(unittest.TestCase):
    def test_cap_integrals(self):
        caps, rankin = geometry()
        self.assertEqual([caps[d] for d in range(3, 7)], [14, 34, 77, 170])
        # Section 4, directly below (17).
        self.assertEqual([rankin[d] for d in range(5, 9)], [60, 107, 184, 309])

    def test_simplex(self):
        values = simplex()
        self.assertEqual(values[3], 13)
        self.assertEqual([values[d] for d in range(4, 25)], [
            26, 48, 85, 146, 244, 401, 648, 1035, 1637, 2569, 4003, 6198,
            9544, 14628, 22324, 33940, 51421, 77664, 116965, 175696, 263285,
        ])

    def test_universal_bound(self):
        # Both endpoints of the piecewise LP formula occur in the SCOD table.
        self.assertEqual([levenshtein(d) for d in range(3, 26)], [
            13, 26, 48, 84, 142, 240, 384, 605, 945, 1478, 2328, 3546, 5460,
            8364, 12373, 18199, 26771, 39655, 59693, 88391, 130340, 196560, 282687,
        ])


class UpperHistoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.start = upper.comparisons(git)
        cls.inputs = [*upper.sources(cls.start, GITHUB), *upper.releases(git, MSK, PROJECT, GITHUB)]
        cls.initial, cls.rows = upper.replay(cls.inputs)
        with (HERE / "upper-summary.csv").open(newline="", encoding="utf-8") as f:
            cls.summary = {int(row["dimension"]): row for row in csv.DictReader(f)}
        cls.current = {d: int(r["upper"]) for d, r in cls.summary.items()}

    def test_record_beats_the_running_minimum_by_at_least_one(self):
        def source(day, count):
            return Source(f"s{day}", f"2026-09-0{day}", "reported", "team",
                          "test", f"9={count}", "test", "")
        events = [source(1, 363), source(4, 361), source(2, 361),
                  source(3, 365), source(5, 360)]
        _, data = upper.replay(events, [9])
        self.assertEqual([(r.source.id, r.before, r.upper, r.reduction) for r in data[9]],
                         [("s2", 363, 361, 2), ("s5", 361, 360, 1)])
        with self.assertRaises(ValueError):
            upper.replay([source(1, "360.90")], [9])

    def test_contiguous_integer_chains(self):
        self.assertEqual(set(self.summary), set(DIMENSIONS))
        lower = {d: int(s["lower"]) for d, s in self.summary.items()}
        upper.verify(self.initial, self.rows, self.start, lower, MSK)
        reductions = Counter()
        for d, series in self.rows.items():
            previous = int(self.summary[d]["initial_upper"])
            for step in series:
                self.assertEqual(previous, step.before)
                self.assertLess(step.upper, step.before)
                previous = step.upper
                if step.race:
                    reductions[d] += step.reduction
            self.assertEqual(previous, self.current[d])
            self.assertEqual(self.start[d] - reductions[d], previous)
            self.assertEqual(reductions[d], int(self.summary[d]["race_reduction"]))
        self.assertEqual({d for d in DIMENSIONS if lower[d] == self.current[d]}, upper.SOLVED)
        self.assertEqual(sum((c for _, c in upper.contributors(self.rows)), Counter()), reductions)

    def test_only_decreases_in_export(self):
        data = list(csv.DictReader(StringIO(upper.changes(self.rows))))
        self.assertEqual(len(data), sum(map(len, self.rows.values())))
        for row in data:
            self.assertGreater(int(row["reduction"]), 0)
            self.assertEqual(int(row["previous_upper"]) - int(row["upper"]), int(row["reduction"]))
            self.assertTrue(row["source"])
        self.assertFalse(any("036e268" in r["source"] for r in data))
        self.assertEqual([(r.source.credit, r.upper) for r in self.rows[9] if r.race][:2],
                         [("Chance Kremer", 361), (PROJECT, 360)])

    def test_project_calculations_have_local_sources(self):
        sources = {r.id: r.source for r in self.inputs}
        for key in ("cap72", "layers2", "layers16"):
            path, _, fragment = sources[key].partition("#")
            text = (HERE / path).read_text(encoding="utf-8")
            anchors = {line.lstrip("# ").lower().replace(" ", "-")
                       for line in text.splitlines() if line.startswith("##")}
            self.assertIn(fragment, anchors, key)

    def test_historical_and_release_order(self):
        self.assertEqual([s.upper for s in self.rows[3]], [13, 12])
        self.assertEqual([s.upper for s in self.rows[4]], [32, 26, 25, 24])
        self.assertEqual([s.upper for s in self.rows[6] if s.race][:2], [76, 75])
        self.assertEqual([s.upper for s in self.rows[7] if s.race][:2], [132, 130])
        for d, n, expected in [(16, 7314, "cai16d24"), (17, 10957, "cai17d24"), (18, 16380, "wave1")]:
            self.assertEqual([s.source.id for s in self.rows[d] if s.upper == n], [expected])
        self.assertEqual([s.upper for s in self.rows[48] if s.race][:8],
                         [847279348, 846960383, 840594531, 836250000, 835210000,
                          834580000, 834573813, 834570813])
        self.assertEqual([s.upper for s in self.rows[72] if s.race][:3],
                         [2545610861876, 2545570257244, 2545567277226])
        for source, expected in [("gu1", 3), ("gu2", 3), ("layers2", 29), ("layers16", 14)]:
            self.assertEqual(sum(s.source.id == source for t in self.rows.values() for s in t), expected)

    def test_external_bounds_before_repository_releases(self):
        release = git("show", f"{upper.LP_COMMIT}:{upper.TABLE}")
        for row in csv.DictReader(StringIO(release)):
            d = int(row["dimension"])
            if d <= 48:
                # The initial table records the previous outside bounds directly
                # in the upper column when a new proof was still missing.
                prior = int(row["previous_upper"] or row["upper"])
                self.assertEqual(upper.at(self.initial, self.rows, d, "2026-12-25 23:59:59"), prior)
            else:
                self.assertIn("920777b-projected", [s.source.id for s in self.rows[d]])

    def test_percentages_and_figure(self):
        ranks = upper.ranking(self.start, self.current)
        ratios = [Fraction(self.start[d] - self.current[d], self.start[d]) for d in ranks]
        self.assertEqual(ratios, sorted(ratios, reverse=True))
        self.assertGreater(min(ratios), 0)
        tree = ElementTree.parse(HERE / "upper-bounds.svg")
        lines = tree.findall(".//{*}polyline")
        self.assertEqual([len(x.attrib["points"].split()) for x in lines], [96, 96])
        labels = [node.text for node in tree.findall(".//{*}text")]
        for d, ratio in zip(ranks[:5], ratios[:5]):
            self.assertIn(f"{d}D", labels)
            self.assertIn(f"{float(ratio):.4%}", labels)


if __name__ == "__main__":
    unittest.main()
