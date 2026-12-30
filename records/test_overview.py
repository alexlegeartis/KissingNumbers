"""Regression tests for the root tables, including ties and changes of leader."""

from collections import defaultdict
import csv
from decimal import Decimal
import json
import re
import unittest
from xml.etree import ElementTree

from build import HERE, ROOT, git
from common.readme_bounds import project_rows
from credits import TEAM, source_label
from overview import BEGIN, END, Entry, compare
from participation import colors
from upper import LP_COMMIT, TABLE


class Comparisons(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.block = (ROOT / "README.md").read_text().split(BEGIN)[1].split(END)[0]
        cls.tables = {}
        for name in ("lower", "upper"):
            rows = defaultdict(dict)
            with (HERE / f"{name}-shares.csv").open(newline="") as src:
                for r in csv.DictReader(src):
                    rows[int(r["dimension"])][r["contributor"]] = r
            cls.tables[name] = rows

    def test_input_year_from_full_date(self):
        for kind in ("sum", "derived"):
            entry = Entry(52416604, "Direct sum", "2026-08-29", "link", kind, "48D ⊕ 11D")
            self.assertEqual(entry.date, "2026 inputs")
        row = next(line for line in self.block.splitlines() if line.startswith("| [59]("))
        self.assertIn("2026 inputs", row.split("|")[2])

    def test_change_of_leader(self):
        def event(n, who):
            return Entry(n, who, "2026", "link", "reported", "test")

        first, a, b, tie, c = event(100, "A"), event(102, TEAM), event(106, "B"), event(106, TEAM), event(109, "C")
        r = compare([first, a, b, c], [first, a, b, tie, c], 109)
        self.assertEqual((r.result.value, r.external.value, r.percent), (106, 109, 6))
        self.assertEqual(r.amounts, {TEAM: 2, "B": 4, "C": 3})
        self.assertIsNone(compare([first, b], [first, b, tie], 106))

    def test_joint_work_and_catchups(self):
        rows = self.tables["lower"]
        self.assertEqual(int(rows[25][TEAM]["spheres"]), 527)
        self.assertEqual(int(rows[26][TEAM]["spheres"]), 2520)
        self.assertEqual(int(rows[32][TEAM]["starting_record"]), 352320)
        self.assertEqual(int(rows[32][TEAM]["spheres"]), 79480)
        self.assertEqual(int(rows[31][TEAM]["external_best"]), 277606)
        self.assertEqual(int(rows[38]["Carder + project lift"]["spheres"]), 2244)
        self.assertIn("**201,236**<br>[Rustem Takhanov]", self.block)
        self.assertNotIn("Kravatskiy", self.block)

    def test_priority_comes_from_strict_changes(self):
        # Same displayed dates. The record chain, not tie order, decides priority.
        def result(n, who):
            return Entry(n, who, "2026-12-01", "link", "reported", "test")

        old, first = result(110, "A"), result(108, TEAM)
        outside, match = result(105, "B"), result(105, TEAM)
        observations = [old, first, outside, match]
        r = compare([old, first, outside], observations, 105, floor=100)
        self.assertTrue(r.matched)
        self.assertFalse(r.project_first)
        self.assertEqual(r.amounts, {TEAM: 2, "B": 3})
        r = compare([old, first, match], observations, 105, floor=100)
        self.assertTrue(r.project_first)
        self.assertFalse(r.matched)
        self.assertEqual(r.amounts, {TEAM: 5})

    def test_matches_in_both_columns(self):
        rows = project_rows()
        self.assertEqual({d for d, (_, first) in rows.items() if not first}, {26, 27, 28})
        self.assertTrue(all(current for _, current in project_rows(include_matches=True).values()))
        lower = self.block.split("## Upper bounds")[0]
        for d in (18, 26, 27, 28):
            line = next(s for s in lower.splitlines() if s.startswith(f"| [{d}]("))
            project, outside = [s.split("<br>")[0] for s in line.split(" | ")[2:4]]
            first, matched = (project, outside) if d == 18 else (outside, project)
            self.assertEqual(first, f"**{rows[d][0]:,}**")
            self.assertEqual(matched, f"{rows[d][0]:,} *matched*")
            with self.assertRaises(ValueError):
                project_rows(line.replace(matched, first))
        self.assertIn("Matched by this project", (HERE / "lower-comparison.svg").read_text())

    def test_named_contributions(self):
        self.assertEqual(len(set(colors(32, "#006c69"))), 32)
        chart = ElementTree.parse(HERE / "lower-comparison.svg")
        labels = {el.text for el in chart.findall(".//{*}text")}
        self.assertNotIn("Others", labels)
        segments = [el.text for el in chart.findall(".//{*}rect/{*}title")]
        for d, credits in self.tables["lower"].items():
            if len(credits) == 1:
                continue
            for name, row in credits.items():
                label = source_label(name)
                self.assertIn(label, labels)
                count = f"{int(row['spheres']):,}"
                self.assertTrue(any(t.startswith(f"{d}D — {label}, +{count} (") for t in segments))
                self.assertIn(f"| {label} | {count} |", self.block)

    def test_visible_sources_and_dates(self):
        self.assertNotIn("·", self.block)
        self.assertNotRegex(self.block, r"\bby \d")
        self.assertNotRegex(self.block, r"\bTable \d")
        for line in self.block.splitlines():
            if line.startswith("| [") and "](records/" in line:
                # The external result needs its own citation even when it
                # coincides with the starting record.
                external = line.split(" | ")[3]
                if external != "—":
                    self.assertRegex(external, r"\]\([^)]+\)<br>[^<]*\b\d{4}\b")
        for label, url in re.findall(r"\[([^\]]+)\]\((https://arxiv\.org/[^)]+)\)", self.block):
            revision = re.search(r"v\d+(?=#|$)", url)
            self.assertIsNotNone(revision, url)
            self.assertIn(revision[0], label)
        for d in range(25, 32):
            row = next(s for s in self.block.splitlines() if s.startswith(f"| [{d}]("))
            version, page, day = (1, 6, "17 Nov 2025") if d <= 30 else (2, 7, "21 Jan 2026")
            self.assertIn(f"[Ma et al., PackingStar v{version}]"
                          f"(https://arxiv.org/pdf/2511.13391v{version}#page={page})"
                          f"<br>{day}", row)
        self.assertIn("2607.20359v4#S5)<br>29 Aug 2026", self.block)

    def test_integer_exclusions(self):
        r = self.tables["upper"][9][TEAM]
        self.assertEqual((r["starting_record"], r["project_best"], r["spheres"]), ("361", "360", "1"))
        self.assertEqual(r["share_percent"], "100")
        self.assertEqual(Decimal(r["gap_closed_percent"]), Decimal(100)/55)
        self.assertEqual(self.tables["upper"][49][TEAM]["external_best"], "")

    def test_retrospective_sources(self):
        lower, upper = self.block.split("## Upper bounds")
        self.assertNotIn("2026 comparison", self.block)
        review = json.loads((ROOT / "common/source_review_20261028_z8.json").read_text())
        self.assertEqual(review["review_date"], "2026-10-28")
        self.assertIn("Evaluated 28 Oct 2026", lower)
        self.assertIn("Edel–Rains–Sloane (1998) + Golay lift (2001)", lower)
        self.assertEqual(sum(review["derived_ers_comparison96"]["terms"].values()),
                         int(self.tables["lower"][96][TEAM]["starting_record"]))
        frozen = git("show", f"{LP_COMMIT}:{TABLE}").splitlines()
        self.assertEqual(upper.count("Floor certified 26 Dec 2026"), 47)
        for d in range(49, 97):
            line = next(s for s in upper.splitlines() if s.startswith(f"| [{d}]("))
            if d == 72:
                self.assertIn("H. Cohn (table)", line)
                self.assertNotIn("Floor certified", line)
                continue
            match = re.search(r"bounds_9_96\.csv\?plain=1#L(\d+)", line)
            self.assertIsNotNone(match)
            source = next(csv.DictReader([frozen[0], frozen[int(match[1])-1]]))
            self.assertEqual(int(source["dimension"]), d)
            self.assertEqual(source["previous_upper"], self.tables["upper"][d][TEAM]["starting_record"])

    def test_integrity(self):
        for name, count in (("lower", 70), ("upper", 87)):
            rows = self.tables[name]
            self.assertEqual(len(rows), count)
            self.assertEqual(rows.keys(), project_rows(upper=name == "upper").keys())
            for amounts in rows.values():
                base = amounts[TEAM]
                total = abs(int(base["latest"])-int(base["starting_record"]))
                self.assertEqual(sum(int(r["spheres"]) for r in amounts.values()), total)
                for r in amounts.values():
                    self.assertGreater(int(r["spheres"]), 0)
                    self.assertEqual(Decimal(r["share_percent"]), Decimal(100)*int(r["spheres"])/total)
            figure = name + "-comparison.svg"
            self.assertIn(f"(records/{figure})\n\n| n", self.block)
            for svg in (figure, name+"-bounds.svg"):
                labels = [el.text for el in ElementTree.parse(HERE / svg).findall(".//{*}text")]
                self.assertNotIn("·", " ".join(labels))
                self.assertIn(TEAM, labels)
                self.assertNotIn("Kravatskiy", " ".join(labels))
        self.assertEqual(self.block.count("!["), 2)
        for link in re.findall(r"\]\(([^)]+)\)", self.block):
            if link.startswith("https://"):
                continue
            path, _, anchor = link.partition("#")
            dest = ROOT / path
            self.assertTrue(dest.exists(), link)
            if re.fullmatch(r"\d+d", anchor):
                self.assertIn("### "+anchor.upper()+"\n", dest.read_text())


if __name__ == "__main__":
    unittest.main()
