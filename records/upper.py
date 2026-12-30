"""Join published upper estimates, evaluations of general bounds and proof releases."""

from collections import Counter
import csv
from dataclasses import dataclass
from datetime import datetime
from fractions import Fraction
from io import StringIO
import json
import re

from credits import contributor, source_label, source_link
from timeline import CUTOFF, DIMENSIONS, HERE, KINDS, Source
from upper_math import geometry, levenshtein, simplex

ROOT = HERE.parent
AUGUST = "verifications/closed/dim32-44-ers-audit/data"
TABLE = "upper_bounds/bounds_9_96.csv"
LEGACY = "upper_bounds/certificates.json"
LP_COMMIT = "56279d4b7e69eabeda31fdbcec4bfa017452a9be"
SOLVED = {1, 2, 3, 4, 8, 24}
METHODS = {
    "blocks": "Block inequalities",
    "edges": "Coupled three-point SDP",
    "bands": "Contact bands",
    "bisector": "Bisector caps",
    "bisectors": "Bisector caps",
    "neighbors": "Projected neighbors",
    "adaptive": "Adaptive bisectors",
    "refined": "Refined coupled SDP",
    "projected": "Two projections",
    "layered": "Refitted height layers",
    "ranked": "Nested cap counts",
    "reused": "Fixed matrices at smaller sizes",
}


@dataclass(frozen=True)
class Drop:
    source: Source
    before: int
    upper: int

    @property
    def reduction(self):
        return self.before - self.upper

    @property
    def race(self):
        return self.source.when[:10] > CUTOFF


def counts(values):
    return " ".join(f"{d}={n}" for d, n in values.items())


def comparisons(git):
    august = {int(d): row[0 if int(d) in SOLVED else 1]
              for d, row in json.loads((ROOT / AUGUST / "cohn_upper.json").read_text()).items()}
    # Check the transcription against the archived page, including its 72D
    # row and the six merged cells with a ratio of one in the next column.
    page = (ROOT / AUGUST / "cohn_kissing.html").read_text(encoding="utf-8")
    archived = {}
    for row in page.split("<tr>"):
        cells = re.findall(r'<td(?: colspan="2")?>([0-9]+)</td>', row.split("</tr>")[0])
        if cells:
            archived[int(cells[0])] = int(cells[1 if 'colspan="2"' in row else 2])
    if archived != august:
        raise ValueError("August transcription disagrees with the archived table")
    frozen = csv.DictReader(StringIO(git("show", f"{LP_COMMIT}:{TABLE}")))
    floors = {int(r["dimension"]): int(r["previous_upper"]) for r in frozen
              if r["comparison"] == "optimal_two_point_LP_floor"}
    if (set(august) != set(range(1, 49)) | {72} or set(floors) != set(range(49, 97))
            or floors[72] != august[72]):
        raise ValueError("Unexpected coverage or 72D disagreement in opening tables")
    return august | floors


def sources(start, github):
    caps, rankin = geometry()
    yield Source("elementary", "", "elementary", "Elementary geometry", "Line and circle",
                 "1=2 2=6", "UPPER_SOURCES.md#elementary", "")
    yield Source("caps", "", "elementary", "Disjoint caps", "Area comparison",
                 counts(caps), "UPPER_SOURCES.md#caps", "")
    yield Source("rankin", "1955-07", "derived", "R. A. Rankin", "Weighted spherical caps",
                 counts(rankin), "https://doi.org/10.1017/S2040618500033219",
                 "Theorem 2, equation (14). Section 4 prints the floors for 5–8D.")
    boroczky = simplex()
    yield Source("simplex", "1978-09", "derived", "Coxeter / Böröczky", "Simplex density bound",
                 counts({d: boroczky[d] for d in range(25, 97)}),
                 "https://www.math.bas.bg/serdica/2012/2012-507-522.pdf#page=4",
                 "Equation (2) evaluated in the higher dimensions. "
                 "See the [volume calculation](UPPER_SOURCES.md#simplex-density).")
    yield Source("levenshtein", "1979", "derived", "V. I. Levenshtein", "Universal LP bound",
                 counts({d: levenshtein(d) for d in range(4, 97) if d not in (8, 24)}),
                 "https://arxiv.org/pdf/1507.03631#page=5",
                 "Theorem 2 at s = 1/2. The exact cases in 8D and 24D have joint credit.")
    with (HERE / "upper-literature.csv").open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            entry = Source(**row)
            if entry.id == "boroczky-1978" and any(n != boroczky[d] for d, n in entry.values()):
                raise ValueError("Simplex calculation disagrees with a published floor")
            yield entry
    archive = github + "blob/75a4047263135c4b4a84b9dd58c4bbbbf03177bd/" + AUGUST + "/cohn_kissing.html"
    yield Source("august", "2026-08-26", "by", "Leijenhorst & de Laat", "Cohn table · ref. 10",
                 counts({d: start[d] for d in range(25, 49)}), archive + "#L439-L605",
                 "Attribution per the archived 25–48D table. The cited paper tabulates results through 23D.")
    yield Source("august72", "2026-08-26", "by", "H. Cohn (table)", "Archived 72D row",
                 counts({72: start[72]}), archive + "#L606-L612",
                 "The archived integer equals the independently checked two-point LP floor.")
    yield Source("twopoint", CUTOFF, "cutoff", "Delsarte two-point LP", "Floor certified 26 Dec 2026",
                 counts({d: start[d] for d in range(49, 97) if d != 72}),
                 github + f"blob/{LP_COMMIT}/{TABLE}",
                 "This project used the [integer floors over all degrees]"
                 "(../upper_bounds/BANDS.md#sharp-integer-comparison-for-the-two-point-lp) "
                 "retrospectively for the 29 August cutoff. Cohn’s table already covered 72D.")


def releases(git, msk, project, github):
    """The first seven releases name the first excluded size. CSV names the last allowed."""
    log = git("log", "--full-history", "--reverse", "--format=%ct %H %an", "--", LEGACY, TABLE)
    use_csv = False
    for line in log.splitlines():
        stamp, sha, name = line.split(" ", 2)
        credit = project if name in {"alexlegeartis", "Alex Kravatsky"} else name
        when = datetime.fromtimestamp(int(stamp), msk).strftime("%Y-%m-%d %H:%M:%S")
        use_csv |= sha == LP_COMMIT
        text = git("show", sha + ":" + (TABLE if use_csv else LEGACY))
        groups = {}
        if use_csv:
            for r in csv.DictReader(StringIO(text)):
                key = r["evidence"].split("_")[0]
                if key != "reference":
                    groups.setdefault(key, {})[int(r["dimension"])] = int(r["upper"])
        else:
            groups["legacy"] = {int(d): r["N"] - 1 for d, r in json.loads(text).items()}
        for key, values in groups.items():
            method = ("Three-point certificate" if key == "legacy" else METHODS[key])
            yield Source(sha[:7] + "-" + key, when, "reported", credit, method,
                         counts(values), github + "commit/" + sha, "")


def replay(entries, dimensions=DIMENSIONS):
    """Accept only a new integer minimum. Never move the predecessor back up."""
    rows = {d: [] for d in dimensions}
    initial = {}
    seen = set()
    for r in sorted(entries, key=lambda s: s.when):
        if (r.id in seen or not re.fullmatch(r"[a-z0-9-]+", r.id)
                or r.kind not in KINDS or not r.counts or not r.source or not r.credit):
            raise ValueError(f"Bad upper source {r.id}")
        seen.add(r.id)
        if r.when:
            datetime.fromisoformat(r.when + {4: "-01-01", 7: "-01", 10: "", 19: ""}[len(r.when)])
        elif r.kind != "elementary":
            raise ValueError(f"Missing date in {r.id}")
        dims = set()
        for d, value in r.values():
            if d in dims:
                raise ValueError(f"Duplicate {d}D in {r.id}")
            dims.add(d)
            if d not in initial:
                initial[d] = (r, value)
                continue
            best = rows[d][-1].upper if rows[d] else initial[d][1]
            if value < best:
                rows[d].append(Drop(r, best, value))
    if set(initial) != set(rows):
        raise ValueError("Missing starting upper bound")
    return initial, rows


def at(initial, rows, d, when="9999"):
    return next((s.upper for s in reversed(rows[d]) if s.source.when <= when), initial[d][1])


def verify(initial, rows, start, lower, msk):
    with (ROOT / TABLE).open(newline="", encoding="utf-8") as f:
        current = {int(r["dimension"]): int(r["upper"]) for r in csv.DictReader(f)}
    if set(current) != set(range(9, 97)) - {24}:
        raise ValueError("Incomplete upper certificate table")
    current.update({1: 2, 2: 6, 3: 12, 4: 24, 5: 43, 6: 75, 7: 130, 8: 240, 24: 196560})
    for d, upper in current.items():
        opening = at(initial, rows, d, CUTOFF + " 23:59:59")
        if start[d] != opening:
            raise ValueError(f"{d}D opening: {opening} vs {start[d]}")
        if at(initial, rows, d) != upper or lower[d] > upper or (lower[d] == upper) != (d in SOLVED):
            raise ValueError(f"{d}D endpoint: {lower[d]}, {at(initial, rows, d)} vs {upper}")
        if sum(s.reduction for s in rows[d] if s.race) != start[d] - upper:
            raise ValueError(f"{d}D credit mismatch")
    # A snapshot can lag a certificate. A tighter value requires more research.
    for folder in ("common", "upper_bounds"):
        for path in (ROOT / folder).glob("cohn_20*.json"):
            snapshot = json.loads(path.read_text())
            if stamp := snapshot.get("retrieved_at_utc"):
                dt = datetime.fromisoformat(stamp.replace("Z", "+00:00"))
                when = dt.astimezone(msk).isoformat(sep=" ")[:19]
            else:
                when = snapshot["retrieved_date"] + " 23:59:59"
            for item in snapshot["bounds"]:
                d = item["dimension"]
                if at(initial, rows, d, when) > item.get("upper_bound", item.get("upper")):
                    raise ValueError(f"Missing earlier {d}D result before {path.name}")
    return current


def spreadsheet(headers, data):
    stream = StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(headers.split())
    writer.writerows(data)
    return stream.getvalue()


def changes(rows):
    return spreadsheet(
        "dimension when_msk period kind previous_upper upper reduction credit method id source",
        ((d, r.when, "race" if step.race else "earlier", r.kind, step.before, step.upper,
          step.reduction, r.credit, r.method, r.id, r.source)
         for d, steps in rows.items() for step in steps for r in [step.source]))


def comparison_table(initial, rows, lower, opening, upper):
    return spreadsheet(
        "dimension initial_upper opening_upper race_steps race_reduction reduction_percent "
        "lower upper gap last_source",
        ((d, initial[d][1], opening[d], sum(s.race for s in rows[d]), opening[d]-upper[d],
          f"{100 * (opening[d]-upper[d]) / opening[d]:.8f}", lower[d], upper[d],
          upper[d]-lower[d], (rows[d][-1].source if rows[d] else initial[d][0]).id)
         for d in DIMENSIONS))


def contributors(rows):
    amounts = {}
    for d, steps in rows.items():
        for step in steps:
            if step.race:
                who = step.source.credit
                amounts.setdefault(who, Counter())[d] += step.reduction
    return sorted(amounts.items(), key=lambda item: -sum(item[1].values()))


def ranking(opening, upper):
    return sorted((d for d in DIMENSIONS if upper[d] < opening[d]),
                  key=lambda d: Fraction(upper[d], opening[d]))


def label(r):
    prefix = {"derived": "*formula* ", "by": "*documented* ", "cutoff": "*comparison* "}
    return prefix.get(r.kind, "") + (r.when[:10] or "Undated")


def guide(initial, rows, lower, start, upper, date):
    race = [s for series in rows.values() for s in series if s.race]
    kinds = Counter(s.source.kind for series in rows.values() for s in series if not s.race)
    ranked = ranking(start, upper)
    lines = [
        "# Kissing number upper bounds in dimensions 1–96", "",
        f"Through {date} &emsp; [By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; "
        "[Methods and sources](UPPER_SOURCES.md) &emsp; [All decreases](upper-chronology.csv) &emsp; "
        "[Current intervals](upper-summary.csv) &emsp; [Lower bounds](CHRONOLOGY.md)", "",
        "An upper bound U rules out every configuration of U + 1 spheres. Each table "
        "follows the **smallest integer upper bound** in the sources reviewed here. "
        "Only a decrease of at least one sphere enters the history. "
        "Each starting value is given separately.", "",
        f"Before the race, the chains contain **{kinds['published']+kinds['by']}** decreases "
        f"from papers and tables, **{kinds['derived']}** evaluations of historical formulas "
        f"and **{kinds['cutoff']}** retrospective LP comparisons. "
        "The formula dates refer to the methods. Only race results enter the contributor totals.", "",
        "[![Kissing number intervals and the largest percentage reductions in 1–96D]"
        "(upper-bounds.svg)](upper-bounds.svg)", "",
        "## Spheres excluded", "",
        f"From 30 August 2026 through {date} the race includes **{len(race):,} decreases** "
        f"in **{len(ranked)} dimensions**. A change from U to V earns U − V. "
        "A later proof of the same integer earns nothing. "
        "In [9D](#9d), Kremer took 363 to 361, and this project took 361 to 360.", "",
        "The opening comparisons use the [August table](UPPER_SOURCES.md#opening-comparisons) "
        "through 48D and a **retrospective** two-point linear programming (LP) calculation "
        "in 49–96D. The latter was certified in December. The totals depend on these "
        "comparisons and the order of the reports found. Worldwide priority is uncertain.", "",
        "| Contributor or team | Dimensions | Decreases | Excluded in 1–48D | Excluded in 49–96D | Total |",
        "|:--|--:|--:|--:|--:|--:|",
    ]
    for name, amounts in contributors(rows):
        total = sum(amounts.values())
        small = sum(n for d, n in amounts.items() if d <= 48)
        steps = sum(s.source.credit == name for s in race)
        lines.append(f"| {contributor(name)} | {len(amounts)} | {steps} | {small:,} | {total-small:,} | **{total:,}** |")
    small = sum(start[d]-upper[d] for d in DIMENSIONS if d <= 48)
    total = sum(start.values()) - sum(upper.values())
    lines += [f"| **All contributors** | **{len(ranked)}** | **{len(race)}** | **{small:,}** "
              f"| **{total-small:,}** | **{total:,}** |", "",
              "## Largest percentage reductions", "",
              "Ranked by the decrease divided by the opening upper bound in each dimension.", "",
              "| Dimension | Opening | Current | Excluded | Reduction |",
              "|--:|--:|--:|--:|--:|"]
    for d in ranked[:10]:
        change = start[d] - upper[d]
        lines.append(f"| [{d}](#{d}d) | {start[d]:,} | {upper[d]:,} | {change:,} | "
                     f"**{change/start[d]:.5%}** |")
    lines += ["", "## By dimension", "",
              "Choose a dimension for the full chain. The gap is the current upper bound minus "
              "the [current lower bound](README.md#by-dimension). The six solved dimensions have zero gap.", "",
              "| Dimension | Lower | Upper | Gap | Race opening | Excluded | Reduction |",
              "|--:|--:|--:|--:|--:|--:|--:|"]
    for d in DIMENSIONS:
        change = start[d] - upper[d]
        reduction = f"{change:,} | {change/start[d]:.5%}" if change else "— | —"
        lines.append(f"| [{d}](#{d}d) | [{lower[d]:,}](README.md#{d}d) | **{upper[d]:,}** | "
                     f"{upper[d]-lower[d]:,} | {start[d]:,} | {reduction} |")

    lines += ["", "## History", "",
              "The **formula** tag dates a theorem evaluated here. **Documented** dates the cited source. The "
              "original result may be older. **Comparison** marks the retrospective LP "
              "baseline. Only bold decreases count in the 2026 race. "
              "Source links in the method column open the paper, data or commit. "
              "The [CSV](upper-chronology.csv) preserves Moscow timestamps when available.", "",
              "[Early history and notation](UPPER_SOURCES.md) &emsp; [Source index](#sources)"]
    references = {}
    for d, series in rows.items():
        origin, n = initial[d]
        references[origin.id] = origin
        interval = (f"τ({d}) = {upper[d]:,}" if d in SOLVED
                    else f"{lower[d]:,} ≤ τ({d}) ≤ {upper[d]:,}")
        lines += ["", f"### {d}D", "", f"**{interval}** &emsp; "
                  f"[Initial upper bound of {n:,}][{origin.id}] &emsp; [Lower history](README.md#{d}d)"]
        if d == 3:
            lines += ["", "In 1694 [Newton and Gregory](CHRONOLOGY.md#newton) "
                      "discussed whether a thirteenth sphere would fit. The proof came in 1953."]
        if series:
            lines += ["", "| Date | Source or contributor | Method | Previous | Upper | Excluded |",
                      "|:--|:--|:--|--:|--:|--:|"]
        for step in series:
            r = step.source
            references[r.id] = r
            drop = f"**{step.reduction:,}**" if step.race else f"{step.reduction:,}"
            method = r.method.replace(" · ", ", ")
            lines.append(f"| {label(r)} | {source_label(r.credit, r.source)} | [{method}][{r.id}] | {step.before:,} | "
                         f"{step.upper:,} | {drop} |")
        lines += ["", "[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; "
                  "[Sources](#sources)"]
    lines += ["", "## Sources", "",
              "The [source table](upper-literature.csv) records dated reports and project calculations. "
              "See [calculation and release notes](UPPER_SOURCES.md) for formulas and Git replay.", ""]
    for r in sorted(references.values(), key=lambda item: item.when):
        if r.notes:
            method = r.method.replace(" · ", ", ")
            lines.append(f"* {label(r)} [{source_label(r.credit, r.source)}, {method}][{r.id}]. {r.notes}")
    lines.append("")
    lines.extend(f"[{key}]: {source_link(r.source)}" for key, r in sorted(references.items()))
    return "\n".join(lines) + "\n"


def generate(git, msk, project, github, lower, day):
    start = comparisons(git)
    entries = [*sources(start, github), *releases(git, msk, project, github)]
    initial, rows = replay(entries)
    upper = verify(initial, rows, start, lower, msk)
    latest = max(day, datetime.fromisoformat(max(s.source.when for series in rows.values()
                                                for s in series)).date())
    date = f"{latest.day} {latest:%B %Y}"
    from chart import draw_upper
    files = {
        "UPPER.md": guide(initial, rows, lower, start, upper, date),
        "upper-chronology.csv": changes(rows),
        "upper-summary.csv": comparison_table(initial, rows, lower, start, upper),
        "upper-bounds.svg": draw_upper(lower, upper, start, ranking(start, upper),
                                       contributors(rows), date),
    }
    return files, entries, rows, upper, latest
