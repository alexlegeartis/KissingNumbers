#!/usr/bin/env python3
"""Replay lower and upper bounds from the local Git history and dated reports."""

import argparse
import csv
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from html import escape
from io import StringIO
import json
from pathlib import Path
import re
import subprocess
import sys

from credits import JOINT, PROJECT, contributor, source_label
from timeline import (check_openings, earlier_rows, full_csv, guide, literature,
                      reconstruct)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from common.readme_bounds import project_rows
from common.published import COHN, floor_for

MSK = timezone(timedelta(hours=3))
GITHUB = "https://github.com/alexlegeartis/KissingNumbers/"
REBUILT = "verifications/improved/dim77-85-gamma72-rebuilt/claims.json"


@dataclass(frozen=True)
class Report:
    dimension: int
    when: str
    credit: str
    count: int
    reference: str
    source: str
    withdrawn: bool = False
    subject: str = ""


@dataclass(frozen=True)
class Step:
    report: Report
    before: int
    added: int
    status: str

    @property
    def best(self):
        return self.before + self.added


def opening():
    """Freeze the race's starting comparisons independently of later registry rebases."""
    counts = {d: COHN[d] if d <= 48 or d == 72 else floor_for(d)[0] for d in range(9, 97)}
    # August ERS audit and Dorofeev–Sun–Wang v4. See SOURCES.md for these choices.
    counts.update({32: 346432, 33: 362048, 34: 381124, 37: 496232,
                   40: 1092000, 41: 1324472, 42: 1792386, 43: 2545056,
                   44: 4153600, 45: 7379838, 46: 12309600, 47: 23766960})
    # The published sign codes alone beat the direct sums in 62D and 63D.
    counts.update({62: 2**26, 63: 2**27})
    # Keep the published 64D dense and weight-16 layers. Bao and Ji, Thm 4.9,
    # give the exact number of weight-four supports. See CHRONOLOGY.md.
    for d in range(65, 72):
        triples = (d - 1) * ((d - 2) // 2) // 3 - int(d % 6 == 0)
        supports = d * triples // 4
        layers = 2**28 + 30828 * 2048 + 16 * supports + 2 * d
        counts[d] = max(layers, counts[64] + COHN[d - 64])
    # Chua's conditional 71D count became applicable with Nebe's 2010 lattice.
    counts[71] = 2603658750
    review = json.loads((ROOT / "common/source_review_20261028_z8.json").read_text())
    counts.update({int(d): n for d, n in review["corrected_published_code_floors"].items()})
    counts[96] = review["derived_ers_comparison96"]["total"]
    return counts


def reports():
    with (HERE / "reports.csv").open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream)
        if next(reader) != ["when_msk", "credit", "reference", "source", "counts"]:
            raise ValueError("Unexpected reports.csv header")
        for when, credit, ref, source, counts in reader:
            stamp = datetime.fromisoformat(when)
            if when not in (stamp.date().isoformat(), stamp.strftime("%Y-%m-%d %H:%M:%S")):
                raise ValueError(f"Expected a date or local timestamp in reports.csv: {when}")
            if not (credit and ref and counts and
                    (source.startswith("https://") or (HERE / source).exists())):
                raise ValueError(f"Incomplete source for {when} {credit}: {source}")
            for item in counts.split():
                d, n = map(int, item.split("="))
                yield Report(d, when, credit, n, ref, source)


# The lower-bound tables put *this work* after either the old bound alone
# (RESULTS), or the old bound and its source (README). Exclude starred caveats,
# the separate SOTA column and the identically numbered upper-bound rows.
ROW = re.compile(r"^\|\s*(\d+)\s*\|[\d,\s]+\|(?:[^|]+\|)?\s*\*\*([\d,\s]+)\*\*\s*\|")


def parse_row(line):
    m = ROW.match(line)
    if m:
        return int(m[1]), int(re.sub(r"[\s,]", "", m[2]))


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, encoding="utf-8")


def repository(dated):
    if git("rev-parse", "--is-shallow-repository").strip() != "false":
        raise ValueError("Rebuilding the race requires full Git history.")
    published = defaultdict(list)
    for r in dated:
        published[r.dimension, r.count].append(r.when)
    # -m includes changes made while resolving merges. Shared rows, rollbacks
    # and later reintroductions cannot generate a second personal best.
    patch = git("log", "--full-history", "--reverse", "-m", "--no-renames",
                "--no-color", "--no-ext-diff", "-U0", "--format=> %ct %H %an%x09%s",
                "HEAD", "--", "RESULTS.md", "README.md")
    changes = []
    for line in patch.splitlines():
        if line.startswith("> "):
            _, ts, sha, author_subject = line.split(" ", 3)
            name, subject = author_subject.split("\t", 1)
            when = datetime.fromtimestamp(int(ts), MSK).strftime("%Y-%m-%d %H:%M:%S")
        elif line.startswith("+|") and (row := parse_row(line[1:])):
            changes.append((when, sha, name, subject, *row))
            # A larger numeric SOTA cell names an outside bound. Require its
            # own source even when a later commit has already overtaken it.
            d, n = row
            cell = line.split("|", 6)[5].strip(" *")
            value = re.sub(r"[\s,]", "", cell)
            if value.isdecimal() and int(value) > n:
                if not any(t <= when for t in published[d, int(value)]):
                    raise ValueError(f"{sha[:8]}: add a dated source for {d}D {value} to reports.csv")

    repaired = {r["dimension"]: r for r in json.loads((ROOT / REBUILT).read_text())}
    seen = defaultdict(int)
    withdrawn = set()
    for when, sha, name, subject, d, n in sorted(changes, key=lambda x: x[0]):
        if n <= seen[d]:
            continue
        who = PROJECT if name in {"alexlegeartis", "Alex Kravatsky", PROJECT} else name
        if who == PROJECT and 25 <= d <= 31 and when.startswith("2026-09"):
            who = JOINT
        retired = (d, n) == (60, 58664259)
        if d in repaired:
            r = repaired[d]
            retired = r["comparison"] < n <= r["withdrawn"] and when[:10] < "2026-12-29"
            if sha.startswith("b2a0658") and n > r["lower_bound"]:
                # This commit ships two stages. Only the second made the main table.
                yield Report(d, when, who, r["lower_bound"], "Rebuild", "../" + REBUILT)
        if retired:
            # Keep the last valid high-water mark for a smaller correction.
            if (d, n) in withdrawn:
                continue
            withdrawn.add((d, n))
        else:
            seen[d] = n
            if (d, n) in {(27, 201566), (40, 1139120)}:
                # Lindow's PR and Smart's octads have their own dated sources.
                continue
        yield Report(d, when, who, n, sha[:8], GITHUB + "commit/" + sha, retired, subject)


def score(start, entries):
    """Maintain one record per dimension, irrespective of the submitting team."""
    result = {d: [] for d in start}
    best = start.copy()
    for r in sorted(entries, key=lambda x: x.when):
        d = r.dimension
        if d not in best or r.count <= 0:
            raise ValueError(f"Bad report: {r}")
        before = best[d]
        if r.withdrawn:
            status = "withdrawn"
        elif r.count > before:
            status = "record"
            best[d] = r.count
        else:
            status = "tie" if r.count == before else "below"
        result[d].append(Step(r, before, best[d] - before, status))
    return result


def verify(start, history, gitrows, readme=None):
    tables = []
    for filename in ("RESULTS.md", "RELEASE_COMPARISONS.md"):
        rows = (parse_row(l) for l in (ROOT / filename).read_text(encoding="utf-8").splitlines())
        tables.append(dict(row for row in rows if row))
    current = {d: n for d, (n, _) in project_rows(readme).items()}
    if not tables[0] or tables[0] != tables[1] or tables[0] != current:
        raise ValueError("Current README and RESULTS construction counts differ")
    registered = {r.dimension: r.count for r in gitrows if not r.withdrawn}
    if registered != tables[0]:
        missing = sorted(set(registered.items()) ^ set(tables[0].items()))
        raise ValueError(f"Git and current tables differ. Check corrections or uncommitted changes: {missing}")
    for d, steps in history.items():
        valid = [s.report.count for s in steps if not s.report.withdrawn]
        if start[d] + sum(s.added for s in steps) != max([start[d], *valid]):
            raise ValueError(f"{d}D contributions do not reconcile")
    for path in [*sorted((ROOT / "common").glob("cohn_*.json")),
                 *sorted((ROOT / "upper_bounds").glob("cohn_*.json")),
                 ROOT / "common/llmcosolver_20261225.json"]:
        data = json.loads(path.read_text(encoding="utf-8"))
        date = data.get("retrieved_date") or data["retrieved_at_utc"][:10]
        for row in data["bounds"]:
            d = row["dimension"]
            if d in start:
                known = [s.best for s in history[d] if s.report.when[:10] <= date]
                bound = row["lower_bound"] if "lower_bound" in row else row["lower"]
                if max([start[d], *known]) < bound:
                    raise ValueError(f"Missing {d}D result in {path.name}")


def spreadsheet(start, history):
    stream = StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(["dimension", "when_msk", "credit", "count", "previous_best",
                  "added", "best", "status", "reference", "source"])
    for d, steps in history.items():
        n = start[d]
        out.writerow([d, "", "", n, "", 0, n, "opening", "Baseline", "SOURCES.md"])
        for s in steps:
            r = s.report
            out.writerow([d, r.when, r.credit, r.count, s.before, s.added, s.best,
                          s.status, r.reference, r.source])
    return stream.getvalue()


def totals(steps):
    gains = Counter()
    for s in steps:
        if s.added:
            gains[contributor(s.report.credit)] += s.added
    return gains


def markdown(start, history, date, past):
    steps = [s for rows in history.values() for s in rows if s.added]
    by_name = totals(steps)
    small = totals(s for s in steps if s.report.dimension <= 48)
    lines = [
        "# Kissing number lower bounds in dimensions 1–96",
        "",
        "[Timeline by dimension](#by-dimension) &emsp; [Historical sources](CHRONOLOGY.md) &emsp; "
        "[Full chronology (CSV)](chronology.csv) &emsp; [Contributor totals](#spheres-added) &emsp; "
        "[Figure](lower-bounds.svg) &emsp; [Upper bounds](UPPER.md)",
        "",
        "Each dimension traces the earlier constructions and the 2026 race in one table. "
        "Inferred bounds are marked separately. The contributor totals cover only the race.",
        "",
        "## Spheres added",
        "",
        f"From 30 August 2026 through {date}, the sources below record **{len(steps):,} increases** "
        f"in **{sum(bool(totals(rows)) for rows in history.values())} dimensions**. "
        "Each new record earns just the difference from the best earlier bound in that dimension. "
        "For example, going from 197,586 to 197,601 in [25D](#25d) earned **one** sphere "
        "because Ma had already reached 197,600.",
        "",
        "[Race events (CSV)](events.csv) &emsp; "
        "[Attribution and sources](SOURCES.md) &emsp; [Update instructions](SOURCES.md#updating-the-history) &emsp; "
        "[Current constructions](../README.md#results-and-construction-history)",
        "",
        "This project includes the joint work with H. Cohn and B. Lindow in 25–31D. The sums span separate problems. "
        "Above 48D the starting comparisons include derived bounds and the counts are much larger. "
        "The figures measure progress in this archive, with no claim of exhaustive worldwide priority.",
        "",
        "| Contributor or team | 9–48D | 49–96D | Total | Dimensions | Increases |",
        "|:--|--:|--:|--:|--:|--:|",
    ]
    for name, gain in by_name.most_common():
        dims = [s.report.dimension for s in steps if contributor(s.report.credit) == name]
        lines.append(f"| {source_label(name)} | {small[name]:,} | {gain-small[name]:,} | **{gain:,}** | "
                     f"{len(set(dims))} | {len(dims):,} |")
    low = sum(small.values())
    total = sum(by_name.values())
    lines.extend([
        f"| **All** | **{low:,}** | **{total-low:,}** | **{total:,}** | | **{len(steps):,}** |",
        "",
        "## By dimension",
        "",
        "Choose a dimension for its complete sequence in this archive. Opening means the "
        "comparison just before 30 August 2026. The last three columns refer to the race. "
        "The [full CSV](chronology.csv) also keeps ties, lower submissions and withdrawn claims.",
        "",
        "| Dimension | Opening | Latest | Added | Gain over opening | Last increase by |",
        "|--:|--:|--:|--:|--:|:--|",
    ])
    for d, earlier in past.items():
        records = [s for s in history.get(d, []) if s.added]
        if records:
            last = records[-1].report
            gain = last.count - start[d]
            lines.append(f"| [{d}](#{d}d) | {start[d]:,} | {last.count:,} | "
                         f"+{gain:,} | +{gain/start[d]:.3%} | {source_label(contributor(last.credit), last.source)} |")
        else:
            n = earlier[-1].best
            lines.append(f"| [{d}](#{d}d) | {n:,} | {n:,} | 0 | 0% | — |")

    lines += ["", "## Record changes", "",
              "The [historical guide](CHRONOLOGY.md) distinguishes construction dates, publications "
              "and **derived** comparisons. *Documented* dates the source confirming the count. *Inputs* dates the "
              "ingredients of a retrospective calculation. *Cutoff* marks the comparison date in "
              "[96D](CHRONOLOGY.md#ers96). The first entry in each chain has no "
              "predecessor. Race timestamps use Moscow time."]
    # Stable commit labels keep an insertion in 25D from renumbering later links.
    commits = {}
    for d, earlier in past.items():
        rows = history.get(d, [])
        gains = totals(rows)
        summary = ", ".join(f"{source_label(author)} **+{n:,}**" for author, n in gains.most_common())
        latest = rows[-1].best if rows else earlier[-1].best
        lines += ["", f"### {d}D", "", f"**τ({d}) ≥ {latest:,}**"]
        if summary:
            lines += ["", "**Race contributions**  " + summary]
        lines += ["", "| Date | Construction or contributor | Previous | New bound | Increase | Source |",
                  "|:--|:--|--:|--:|--:|:--|"]
        lines.extend(earlier_rows(earlier))
        for s in rows:
            if not s.added:
                continue
            r = s.report
            prefix = "*documented* " if r.reference.startswith("By ") else ""
            ref = r.reference.removeprefix("By ")
            if r.source.startswith(GITHUB + "commit/"):
                # The CSV preserves the entire subject. Keep historical registry
                # totals out of the tooltip alongside today's results.
                subject = r.subject.partition(" and register ")[0]
                title = r.when + " MSK" + (" — " + subject if subject else "")
                commits[ref] = f'{r.source} "{escape(title)}"'
                link = f"[{ref}][]"
            else:
                link = f"[{ref}]({r.source})"
            lines.append(f"| {prefix}{r.when[:10]} | {source_label(r.credit, r.source)} | {s.before:,} | "
                         f"{r.count:,} | **+{s.added:,}** | {link} |")
        other = [f"[{source_label(m.source.credit, m.source.source)} ({m.source.when}), {m.count:,}](CHRONOLOGY.md#{m.source.id})"
                 for m in earlier if m.status in {"tie", "below"}]
        if other:
            lines += ["", "**Other early comparisons with no increase**  " + ", ".join(other)]
        if d == 71:
            lines += ["", "The [2001 conditional count](CHRONOLOGY.md#chua) became applicable in "
                      "2010. The [first repository release](../verifications/improved/dim70-71-gamma72-cross-sections/) "
                      "matched it on 30 August 2026."]
        lines += ["", "[All dimensions](#by-dimension) &emsp; [Historical sources](CHRONOLOGY.md) &emsp; "
                  f"[Contributors](#spheres-added) &emsp; [Upper history](UPPER.md#{d}d)"]
    lines.append("")
    lines.extend(f"[{key}]: {url}" for key, url in sorted(commits.items()))
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail if any generated file differs")
    args = parser.parse_args()
    start = opening()
    sources = literature()
    past = reconstruct(sources)
    check_openings(past, start)
    dated = list(reports())
    gitrows = list(repository(dated))
    history = score(start, [*dated, *gitrows])
    steps = [s for rows in history.values() for s in rows]
    day = datetime.fromisoformat(max(s.report.when for s in steps)).date()
    date = f"{day.day} {day:%B %Y}"
    from chart import draw
    import upper
    lower = {d: (history[d][-1].best if history.get(d) else earlier[-1].best)
             for d, earlier in past.items()}
    outputs = {"events.csv": spreadsheet(start, history),
               "README.md": markdown(start, history, date, past),
               "CHRONOLOGY.md": guide(sources, past, history, date),
               "chronology.csv": full_csv(past, history),
               "lower-bounds.svg": draw(start, history, date, PROJECT)}
    import overview
    upper_files, entries, drops, ceiling, latest = upper.generate(git, MSK, PROJECT, GITHUB, lower, day)
    outputs.update(upper_files)
    outputs.update(overview.outputs(past, history, lower, entries, drops, ceiling, latest))
    verify(start, history, gitrows, outputs["../README.md"])
    for file, text in outputs.items():
        path = HERE / file
        if args.check:
            if not path.exists() or path.read_bytes() != text.encode("utf-8"):
                sys.exit(f"{path.name} is stale. Run python3 records/build.py")
        else:
            path.write_bytes(text.encode("utf-8"))
    print(f"{day} | {len(steps)} reports | {sum(s.added > 0 for s in steps)} increases | "
          f"{sum(s.added for s in steps):,} spheres added | "
          f"{len(outputs['upper-chronology.csv'].splitlines()) - 1} upper decreases across all periods")


if __name__ == "__main__":
    main()
