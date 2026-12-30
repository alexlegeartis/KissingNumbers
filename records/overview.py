"""Per-dimension project comparisons, measured from the first strict advance."""

from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from datetime import date
from decimal import Decimal
from io import StringIO
from posixpath import normpath

from common.readme_bounds import project_rows
from credits import TEAM, contributor, source_label, source_link
from project_chart import draw
from timeline import HERE

ROOT = HERE.parent
BEGIN = "<!-- comparisons:start -->"
END = "<!-- comparisons:end -->"


@dataclass(frozen=True)
class Entry:
    value: int
    who: str
    when: str
    source: str
    kind: str
    method: str

    @property
    def date(self):
        if self.kind in ("sum", "derived"):
            return f"{self.when[:4]} inputs"
        if len(self.when) >= 10:
            stamp = date.fromisoformat(self.when[:10]).strftime("%d %b %Y").lstrip("0")
        elif len(self.when) == 7:
            stamp = date.fromisoformat(self.when + "-01").strftime("%b %Y")
        else:
            stamp = self.when
        if self.kind == "by" and not self.source.startswith("https://arxiv.org/"):
            action = {"Brouwer’s table": "Last modified", "H. Cohn (table)": "Archived",
                      "Conway & Sloane tables": "Third edition",
                      "Y. Yu · LoopOPT": "First run recorded"}.get(self.who, "Documented")
            return f"{action} {stamp}"
        return stamp

    @property
    def link(self):
        if not self.source.startswith("https://"):
            return normpath("records/" + self.source)
        return source_link(self.source)

    @property
    def label(self):
        if self.kind == "sum":
            return self.method.split(" (")[0]
        return source_label(self.who, self.link)


@dataclass(frozen=True)
class Comparison:
    previous: Entry
    result: Entry
    external: Entry | None
    record: Entry
    amounts: dict[str, int]
    percent: Decimal
    gap: Decimal | None
    other_ties: tuple[Entry, ...]

    @property
    def latest(self):
        return self.record.value

    @property
    def project_first(self):
        return self.record.who == TEAM

    @property
    def matched(self):
        return not self.project_first and self.result.value == self.latest

    @property
    def shares(self):
        return {who: Decimal(100)*n / sum(self.amounts.values()) for who, n in self.amounts.items()}


def entry(r, n):
    return Entry(n, contributor(r.credit), r.when, r.source, r.kind, r.method)


def compare(records, observations, latest, floor=None):
    """Use strict records for credit and all valid observations for personal bests."""
    first = next((i for i, e in enumerate(records) if e.who == TEAM), None)
    if first is None:
        return None
    if not first:
        raise ValueError("Missing starting record")
    old = records[first-1]
    direction = 1 if floor is None else -1
    best = max if floor is None else min
    # Retrospective calculations are comparisons, not independent submissions.
    external = [e for e in observations if e.who != TEAM and
                e.kind not in {"sum", "derived", "elementary", "cutoff", "context"}]
    other = best(external, key=lambda e: e.value, default=None)
    tied = {}
    for e in external:
        if e.value == other.value and e.who != other.who:
            tied.setdefault(e.who, e)
    project = best((e for e in observations if e.who == TEAM), key=lambda e: e.value)
    amounts = Counter()
    before = old.value
    for e in records[first:]:
        change = direction*(e.value-before)
        if change < 1:
            raise ValueError("Only strict integer changes enter the record chain")
        amounts[e.who] += change
        before = e.value
    if before != latest or sum(amounts.values()) != direction*(latest-old.value):
        raise ValueError("Contributions do not reconcile")
    gain = Decimal(100)*direction*(project.value-old.value)
    gap = gain/(old.value-floor) if floor is not None else None
    # The last strict change establishes priority, even if a later report
    # has the same value or both dates display the same calendar day.
    return Comparison(old, project, other, records[-1], dict(amounts), gain/old.value, gap, tuple(tied.values()))


def lower_rows(past, history, latest):
    result = {}
    for d, steps in history.items():
        archive = [entry(s.source, s.count) for s in past[d]]
        records = [e for e, s in zip(archive, past[d], strict=True) if s.status in {"initial", "record"}]
        for s in steps:
            if s.report.withdrawn:
                continue
            r = s.report
            kind = "by" if r.reference.startswith("By ") else "reported"
            e = Entry(r.count, contributor(r.credit), r.when, r.source, kind, r.reference)
            archive.append(e)
            if s.added:
                records.append(e)
        if row := compare(records, archive, latest[d]):
            result[d] = row
    return result


def upper_rows(entries, drops, latest, lower):
    archive = defaultdict(list)
    for r in sorted(entries, key=lambda r: r.when):
        for d, n in r.values():
            archive[d].append(entry(r, n))
    result = {}
    for d, steps in drops.items():
        records = [archive[d][0], *(entry(s.source, s.upper) for s in steps)]
        if row := compare(records, archive[d], latest[d], lower[d]):
            result[d] = row
    return result


def methods():
    """Retain the precise package and certificate links for each release value."""
    result = {}
    for line in (ROOT / "RELEASE_COMPARISONS.md").read_text(encoding="utf-8").splitlines():
        cells = [x.strip() for x in line.strip("|").split("|")]
        if len(cells) not in (8, 10) or not cells[0].isdigit():
            continue
        n = int("".join(cells[3].strip("*").replace(",", "").split()))
        upper = len(cells) == 8
        result[upper, int(cells[0]), n] = cells[7 if upper else 8]
    return result


def percent(p):
    return f"{p:,.6f}".rstrip("0").rstrip(".") + "%"


def table_row(d, r, upper, lower, links):
    def value(e):
        v = f"{e.value:,}"
        if e.value != r.latest:
            return v
        return f"**{v}**" if e.who == r.record.who else f"{v} *matched*"

    def cited(e):
        if e.kind == "cutoff":
            # The replay date is a scoring cutoff. The source gives the actual
            # evaluation or certificate date, which can be several months later.
            if upper:
                proof = "upper_bounds/BANDS.md#sharp-integer-comparison-for-the-two-point-lp"
                # The frozen CSV starts at 9D, skips 24D and has one header.
                source = f"{e.link}?plain=1#L{d - 8}"
            else:
                proof = "verifications/improved/dim88-96-z8-golay/#attribution-and-comparison-scope"
                source = e.link
            return f"{value(e)}<br>[{e.who}]({proof})<br>[{e.method}]({source})"
        return f"{value(e)}<br>[{e.label}]({e.link})<br>{e.date}"

    old, new, ext = r.previous, r.result, r.external
    page = "UPPER" if upper else "README"
    dimension = f"[{d}](records/{page}.md#{d}d)"
    if upper:
        dimension += f"<br>[{lower[d]:,}](records/README.md#{d}d)"
    proof = new.link
    if upper and new.method in {"Nested cap counts", "Fixed matrices at smaller sizes"}:
        proof = "upper_bounds/SYNTHESIS.md"
    method = links.get((upper, d, new.value), f"[{new.method}]({proof})")
    project = f"{value(new)}<br>{method}<br>{new.date}"
    outside = cited(ext) if ext else "—"
    for e in r.other_ties:
        outside += f"<br>[{e.label}]({e.link})<br>{e.date}"
    share = f"{percent(r.shares[TEAM])}<br>{r.amounts[TEAM]:,}"
    cells = [dimension, cited(old), project, outside, percent(r.percent), share]
    if upper:
        cells.append(percent(r.gap))
    return "| " + " | ".join(cells) + " |"


def spreadsheet(rows):
    raw = StringIO()
    writer = csv.writer(raw, lineterminator="\n")
    writer.writerow(["dimension", "starting_record", "project_best", "external_best", "latest",
                     "project_gain_percent", "gap_closed_percent", "contributor", "spheres", "share_percent"])
    for d, r in rows.items():
        for who, n in r.amounts.items():
            writer.writerow([d, r.previous.value, r.result.value, r.external.value if r.external else "",
                             r.latest, r.percent, r.gap, who, n, r.shares[who]])
    return raw.getvalue()


def breakdown(name, rows, page, verb):
    """Make small contributions readable without relying on color or a CSV download."""
    mixed = [(d, r) for d, r in rows.items() if len(r.amounts) > 1]
    if not mixed:
        return []
    out = ["", f'<a id="{name}-shares"></a>', "", "<details>",
           "<summary>Show contributions by dimension</summary>", "",
           "These dimensions have at least two contributors. Shares count strict changes from the starting record. "
           "Select a dimension to see the individual steps.", "",
           f"| Dimension | Contributor or team | Spheres {verb} | Share |", "|--:|:--|--:|--:|"]
    for d, row in mixed:
        link = f"**[{d}D](records/{page}.md#{d}d)**"
        shares = row.shares
        for who in sorted(shares, key=shares.get, reverse=True):
            out.append(f"| {link} | {source_label(who)} | {row.amounts[who]:,} | {percent(shares[who])} |")
            link = ""
    return [*out, "", "</details>"]


def section(name, rows, lower, links):
    upper = name == "upper"
    anchor = "unrestricted-records" if upper else "results-and-construction-history"
    page = "UPPER" if upper else "README"
    verb = "excluded" if upper else "added"
    count = sum(r.project_first for r in rows.values())
    matched = sum(r.matched for r in rows.values())
    coverage = f"all {count}" if count == len(rows) else f"{count} of {len(rows)}"
    matches = f" and matched it in {matched}" if matched else ""
    if upper:
        note = ("The [December 30 analysis](upper_bounds/SYNTHESIS.md) shows how we lowered "
                "43 [upper bounds](upper_bounds/EXTENDED.md) from December 29. "
                "All 87 bounds beat the [Delsarte LP with one Pfender "
                "function](upper_bounds/PFENDER.md) over all degrees.\n\n"
                "Only reductions of at least one sphere count. **Gap closed** divides the project’s "
                "reduction by the difference between the starting upper bound and the current lower "
                "bound linked under the dimension.\n\n"
                "For 49–96D we use the integer floor of the best Delsarte two-point linear "
                "programming bound over all polynomial degrees. This project released the "
                "certificates on 26 December 2026 and used the floors retrospectively for "
                "the [29 August cutoff](records/UPPER_SOURCES.md#opening-comparisons). "
                "In [72D](records/UPPER.md#72d), Cohn’s August table already gave the same integer.")
    else:
        note = ("Dates marked *inputs* refer to the ingredients of a derived construction. "
                "In [96D](records/CHRONOLOGY.md#ers96), the 28 October calculation combines "
                "earlier results to reconstruct the starting value for 29 August 2026. "
                "The [release comparisons](RELEASE_COMPARISONS.md#results-and-construction-history) "
                "retain the original baselines, methods and record periods.")
    stem = "upper-chronology" if upper else "chronology"
    details = breakdown(name, rows, page, verb)
    shares_link = f"[Shares by dimension](#{name}-shares) &emsp; " if details else ""
    out = [f'<a id="{anchor}"></a>', "", f"## {name.title()} bounds", "",
           (f"**Among the sources reviewed, this project first attained the best upper bound in {coverage} dimensions{matches}.**"
            if upper else f"**This project set the current record in {coverage} dimensions{matches}.**"), "",
           f"[Full history](records/{page}.md#by-dimension) &emsp; [CSV](records/{stem}.csv) &emsp; "
           f"[Contributors](records/{page}.md#spheres-{verb}) &emsp; {shares_link}[Shares CSV](records/{name}-shares.csv)",
           "", note, "",
           f"[![Kissing number {name} bounds, percentage gains and contributions]"
           f"(records/{name}-comparison.svg)](records/{name}-comparison.svg)", ""]
    cols = ["n / lower" if upper else "n", "Starting record", "This project", "Best external",
            "Gain", f"Project share<br>Spheres {verb}"]
    if upper:
        cols.append("Gap closed")
    out += ["| " + " | ".join(cols) + " |", "|--:|:--|:--|:--|" + "--:|"*(len(cols)-4)]
    out.extend(table_row(d, row, upper, lower, links) for d, row in rows.items())
    out.extend(details)
    out.extend(["", "[Back to top](#kissing-numbers-in-dimensions-996) &emsp; "
                "[Current intervals for all 96 dimensions](records/UPPER.md#by-dimension)"])
    return "\n".join(out)


def outputs(past, history, lower, entries, drops, upper, day):
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    before, remaining = text.split(BEGIN)
    _, after = remaining.split(END)
    links = methods()
    files, sections = {}, []
    for name, rows, latest in [
            ("lower", lower_rows(past, history, lower), lower),
            ("upper", upper_rows(entries, drops, upper, lower), upper)]:
        sections.append(section(name, rows, lower, links))
        files[f"{name}-shares.csv"] = spreadsheet(rows)
        files[f"{name}-comparison.svg"] = draw(name, rows, latest, day)
    readme = before + "\n\n".join([BEGIN, *sections, END]) + after
    registered = {d: n for d, (n, _) in project_rows(readme, upper=True).items()}
    if registered != {d: n for d, n in upper.items() if d >= 9 and d != 24}:
        raise ValueError("README and upper certificate values differ")
    files["../README.md"] = readme
    return files
