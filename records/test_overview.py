"""Regression tests for the root tables, including ties and changes of leader."""

from collections import defaultdict
import csv
from decimal import Decimal
import re
import unittest
from xml.etree import ElementTree

from build import HERE, ROOT
from common.readme_bounds import project_rows
from credits import TEAM
from overview import BEGIN, END, Entry, compare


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

    def test_integer_exclusions(self):
        r = self.tables["upper"][9][TEAM]
        self.assertEqual((r["starting_record"], r["project_best"], r["spheres"]), ("361", "360", "1"))
        self.assertEqual(r["share_percent"], "100")
        self.assertEqual(Decimal(r["gap_closed_percent"]), Decimal(100)/55)
        self.assertEqual(self.tables["upper"][49][TEAM]["external_best"], "")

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
