"""Produce a continuous lower-bound chronology without crediting inferred floors."""

import csv
from dataclasses import dataclass
from datetime import date
from io import StringIO
from itertools import groupby
from pathlib import Path
import re

from credits import source_label, source_link

HERE = Path(__file__).resolve().parent
CUTOFF = "2026-08-29"
DIMENSIONS = range(1, 97)
KINDS = {
    "elementary": "Elementary",
    "context": "Historical account",
    "construction": "Construction",
    "published": "Publication",
    "reported": "Report",
    "by": "Dated source",
    "derived": "Derived",
    "cutoff": "Retrospective comparison",
    "sum": "Direct sum",
}


@dataclass(frozen=True)
class Source:
    id: str
    when: str
    kind: str
    credit: str
    method: str
    counts: str
    source: str
    notes: str

    def values(self):
        for item in self.counts.split():
            d, n = map(int, item.split("="))
            if d not in DIMENSIONS or n <= 0:
                raise ValueError(f"{self.id}: bad count {item}")
            yield d, n


@dataclass(frozen=True)
class Milestone:
    source: Source
    before: int
    count: int

    @property
    def best(self):
        return max(self.before, self.count)

    @property
    def status(self):
        if not self.before:
            return "initial"
        if self.before < self.count:
            return "record"
        return "tie" if self.before == self.count else "below"


def literature():
    with (HERE / "literature.csv").open(newline="", encoding="utf-8") as f:
        sources = [Source(**row) for row in csv.DictReader(f)]
    ids = set()
    for r in sources:
        if not r.id.isalnum() or r.id in ids or r.kind not in KINDS or not r.counts:
            raise ValueError(f"Bad literature entry {r.id}")
        ids.add(r.id)
        if r.when:
            padded = r.when + {4: "-01-01", 7: "-01", 10: ""}[len(r.when)]
            if date.fromisoformat(padded).isoformat() > CUTOFF:
                raise ValueError(f"{r.id}: use reports.csv for race events")
        elif r.kind != "elementary":
            raise ValueError(f"Missing date for {r.id}")
    return sorted(sources, key=lambda r: r.when)


def reconstruct(sources):
    """Apply each year's reports first, then take the closure under orthogonal sums."""
    past = {d: [] for d in DIMENSIONS}
    best = {d: 0 for d in DIMENSIONS}

    def add(d, n, source):
        m = Milestone(source, best[d], n)
        past[d].append(m)
        best[d] = m.best

    for year, group in groupby(sources, lambda r: r.when[:4]):
        for r in group:
            for d, n in r.values():
                add(d, n, r)
        if year < "1873":
            continue
        # The summands are strictly smaller, so an ascending pass already
        # handles sums with more than two terms. Each bound is a lower bound
        # on one spherical code size, not a packing density or a Cartesian product.
        for d in DIMENSIONS[1:]:
            a = max(range(1, d//2 + 1), key=lambda k: best[k] + best[d-k])
            b = d - a
            n = best[a] + best[b]
            if n > best[d]:
                method = f"{b}D ⊕ {a}D ({best[b]:,} + {best[a]:,})"
                when = CUTOFF if year == CUTOFF[:4] else year
                add(d, n, Source("sum", when, "sum", "Direct sum", method, "",
                                 "CHRONOLOGY.md#direct-sums", ""))
    return past


def check_openings(past, start):
    for d, target in start.items():
        end = past[d][-1].best
        if end != target:
            raise ValueError(f"Unconnected {d}D history: timeline ends at {end}, race starts at {target}")


def full_csv(past, history):
    stream = StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(["dimension", "period", "date_or_checkpoint", "kind", "attribution",
                  "construction_or_reference", "count", "previous_best", "increase",
                  "best", "status", "reference", "source"])
    for d, milestones in past.items():
        for m in milestones:
            r = m.source
            out.writerow([d, "earlier", r.when, r.kind, r.credit, r.method, m.count,
                          m.before or "", m.best - m.before if m.before else "", m.best,
                          m.status, r.id, r.source])
        for s in history.get(d, []):
            r = s.report
            kind = "by" if r.reference.startswith("By ") else "report"
            out.writerow([d, "race", r.when, kind, r.credit, r.subject or r.reference.removeprefix("By "),
                          r.count, s.before, s.added, s.best, s.status, r.reference, r.source])
    return stream.getvalue()


def earlier_rows(earlier):
    for m in earlier:
        if m.count <= m.before:
            continue
        r = m.source
        prev = f"{m.before:,}" if m.before else "—"
        delta = f"+{m.count - m.before:,}" if m.before else "—"
        prefix = {"sum": "*inputs* ", "derived": "*inputs* ", "by": "*documented* ",
                  "cutoff": "*cutoff* "}.get(r.kind, "")
        if r.kind in {"elementary", "sum"}:
            title = re.sub(r"(\d+)D\b", r"[\1D](#\1d)", r.method)
            link = f"[{KINDS[r.kind]}]({r.source})"
        else:
            title = f"{source_label(r.credit, r.source)}<br>{r.method}"
            link = f"[{KINDS[r.kind]}](CHRONOLOGY.md#{r.id})"
        yield (f"| {prefix}{r.when or '—'} | {title} | {prev} | {m.count:,} | "
               f"{delta} | {link} |")


def note_citation(match):
    link = source_link(match[2])
    version = link.partition("#")[0].rsplit("v", 1)[-1]
    return f"[{match[1]} v{version}]({link})"


def guide(sources, past, history, date_label):
    direct = {
        d: next((m.source for m in entries if m.source.kind not in
                 {"elementary", "sum", "derived", "cutoff"}), None)
        for d, entries in past.items()
    }
    derived_only = sum(source is None for source in direct.values())
    lines = [
        "# A history of kissing number lower bounds, 1–96D",
        "",
        f"Through {date_label} &emsp; [All dimensions](#dimension-index) &emsp; "
        "[Source notes](#source-notes) &emsp; [Full data](chronology.csv) &emsp; "
        "[The 2026 race](README.md#spheres-added) &emsp; [Upper bounds](UPPER.md)",
        "",
        "The question asks how many non-overlapping unit spheres can touch one central sphere. "
        "A configuration of N points with pairwise angles at least 60° proves **τ(d) ≥ N**. "
        "An improvement to a packing density or an upper bound does not raise this number.",
        "",
        "## Reading the chronology",
        "",
        "Select a dimension below. Each row of its history starts at the preceding bound, "
        "including the transition into the repository on 30 August 2026. A later source may "
        "recover an old result, or announce a value already surpassed elsewhere. The "
        "[CSV](chronology.csv) retains these comparisons and withdrawals without advancing the bound.",
        "",
        "* **Construction** dates the object giving the lower bound. The numerical count may "
        "have appeared later. **Publication** uses the first located paper or preprint for the "
        "listed step. **Report** may be a communication described by a subsequent paper.",
        "* **Documented** dates the source confirming the count. The first result may be older. "
        "The year or month is left at its known precision. Entries from one release can show "
        "successive stages of its argument. When one paper compares several methods "
        "on the same date, the order shows how much each method achieves. It need "
        "not reflect the order in which the authors obtained their results.",
        "* **Inputs** dates the ingredients of a retrospective calculation. **Cutoff** "
        "identifies the comparison date for the [October review of 96D](#ers96). "
        "These rows are never credited to an author "
        "as discoveries. A dash in the first date column denotes an undated elementary example.",
        "",
        "This is a sourced reconstruction. For many high dimensions no dedicated early "
        "table entry was found. The direct sums below make the intervening comparisons "
        "explicit. A gap in the bibliography is not proof that no better construction existed.",
        "",
        "## Landmarks",
        "",
        "* **1611–1877.** [Kepler](#kepler) counted six in the plane and twelve in space. "
        "[Newton and Gregory](#newton) discussed whether a thirteenth would fit in 1694. "
        "[Schläfli’s 24-cell](#cell) and the [Korkine–Zolotareff lattices](#kz) "
        "supply the classical configurations through 9D. [Cross-polytopes](#cross) "
        "and the [Aₙ](#an) and [Dₙ](#dn) families give a starting sequence through 96D.",
        "* **1946–1971.** The [1953 covering argument](#cap) supplies early finite bounds "
        "in 43–96D. In [24D](README.md#24d) Leech went from 98,256 in 1964 to 196,560 in 1967. "
        "In [48D](README.md#48d) Leech and Sloane reported 52,416,000 in 1971.",
        "* **1982–2001.** [Laminated lattices](#cs) set the 25–31D comparisons. "
        "[Ericson and Zinoviev](#ez) preceded [Edel, Rains and Sloane](#ers) in 40D and 64D. "
        "The [nonlinear Golay lift](#z8) later changed the comparisons in 90–96D.",
        "* **2010–2025.** [Nebe’s 72D lattice](#g72) gives the large inherited bounds above 72D. "
        "It also makes [Chua’s conditional 2001 count in 71D](#chua) applicable. "
        "[25D](README.md#25d) illustrates the progression from laminated lattices through "
        "Cohn and collaborators, Kallal–Kan–Wang and PackingStar. In [31D](README.md#31d) "
        "[PackingStar v1](#ps1) reported 238,078.",
        "* **2026.** [PackingStar v2](#ps2) raised the 31D count to 238,350. "
        "[43D](README.md#43d) shows why preprint versions matter. The earlier 2,060,399 step "
        "lies between the code bound and the later enumeration of a 1982 cross-section. "
        "For the subsequent race see [attribution and corrections](SOURCES.md).",
        "",
        "## Dimension index",
        "",
        "The second column links to the earliest direct source located for each dimension. "
        f"In **{derived_only} dimensions** the pre-race portion relies entirely on deductions. For these "
        "rows, *Derived only* is followed by the first non-withdrawn race report we found, "
        "even if it fell below a reconstructed comparison. The last column gives the "
        "current endpoint of the same chain.",
        "",
        "| Dimension | Earlier evidence or first race report | Before the race | Latest lower bound |",
        "|--:|:--|--:|--:|",
    ]
    for d, earlier in past.items():
        first = direct[d]
        if first:
            prefix = "Documented " if first.kind == "by" else ""
            evidence = f"[{source_label(first.credit, first.source)}](#{first.id})<br>{prefix}{first.when}"
        else:
            evidence = "*Derived only*"
            report = next((s.report for s in history.get(d, []) if not s.report.withdrawn), None)
            if report:
                evidence += f"<br>[{source_label(report.credit, report.source)}]({report.source}) ({report.when[:10]})"
        latest = history[d][-1].best if history.get(d) else earlier[-1].best
        lines.append(f"| [{d}D](README.md#{d}d) | {evidence} | {earlier[-1].best:,} | "
                     f"[**{latest:,}**](README.md#{d}d) |")
    lines += [
        "",
        "## Elementary constructions",
        "",
        "Use ±1 in one dimension and a regular hexagon in two. In three dimensions the "
        "twelve vectors with two nonzero coordinates ±1, normalized to unit length, work.",
        "",
        "* **Cross-polytope.** The vectors ±eᵢ in d dimensions give **2d** points. "
        "Distinct vectors have dot product 0 or −1.",
        "* **Aₙ.** In d + 1 coordinates the differences eᵢ − eⱼ for i ≠ j lie in "
        "the d-dimensional hyperplane with coordinate sum zero. There are **d(d+1)** of them.",
        "* **Dₙ.** In d coordinates use all four sign choices on each pair of axes, "
        "giving **2d(d−1)** points. Both root constructions have squared norm two "
        "and dot product at most one between distinct vectors. Normalizing gives the required angle.",
        "",
        "## Spherical caps",
        "",
        "Take a maximal configuration. Caps of angular radius π/3 around the points cover "
        "the unit sphere, since any uncovered direction would permit another point. "
        "The sum of their areas is therefore at least the area of the sphere. "
        "With Iₖ(x) the integral of sinᵏ(t) from 0 to x and k = d − 2, the "
        "[covering argument](#cap) gives **τ(d) ≥ ⌈Iₖ(π) / Iₖ(π/3)⌉**.",
        "",
        "The [arithmetic check](test_history.py) uses I₀(x) = x, I₁(x) = 1 − cos x and "
        "k Iₖ(x) = (k−1) Iₖ₋₂(x) − cos(x) sinᵏ⁻¹(x). It rounds the numerator down and "
        "the denominator up with rational bounds. For [96D](README.md#96d), for example, "
        "the result is 10,844,172. The 1953 label dates the argument.",
        "",
        "## Direct sums",
        "",
        "Place two unit-vector configurations in orthogonal subspaces. All cross inner "
        "products are zero, so **τ(a+b) ≥ τ(a) + τ(b)**. For example, [80D](README.md#80d) "
        "inherits 6,218,175,600 + 240 = 6,218,175,840 from Γ₇₂ and E₈. "
        "This also appears in the historical [Nebe–Sloane comparison](../common/published.py).",
        "",
        "Starting in 1873, after processing each year with new evidence, the builder "
        "takes the largest available sum over all splits in ascending dimension order. "
        "The 2026 pass ends on 29 August. These are year-end reconstructions, so a reported "
        "improvement within a year can precede a stronger sum using that year’s inputs. "
        "Direct sums stop at the handoff to the separately scored race.",
        "",
        "In 68–71D the 64D result alone extends by 24, 40, 72 and 126. "
        "The code and section comparisons below raise these starting values further. "
        "The original comparisons in the construction registry remain historical.",
        "",
        "## Four-coordinate layers",
        "",
        "Keep the [64D ERS](#ers) sign code of size 2²⁸ and the 30,828 supports of size "
        "16 with 2,048 signs each. Extend them by zeros. Use all 16 sign patterns on each "
        "of Q four-element subsets of the d coordinates, with no shared triple. Include "
        "the 2d signed axes. After normalization, two different supports of size four "
        "have inner product at most 2/4, two sign patterns on one support differ in at "
        "least one position, and adjacent layers have a support-size ratio of four. "
        "This yields **2²⁸ + 30,828 × 2,048 + 16Q + 2d**.",
        "",
        "| Dimension | Q from [Bao and Ji v1, Theorem 4.9](https://arxiv.org/pdf/1401.2022v1#page=13) | Result |",
        "|--:|--:|--:|",
        *(f"| [{d}D](README.md#{d}d) | {(n - 2**28 - 30828 * 2048 - 2*d) // 16:,} | {n:,} |"
          for d, n in sorted(pair for s in sources if s.id in {'sqs65', 'sqs', 'sqs71'}
                             for pair in s.values())),
        "",
        "The [65D](#sqs65) and [66–70D](#sqs) inputs predate the final theorem. "
        "In [71D](#sqs71) this method is overtaken by a [section of Γ₇₂](#chua). "
        "The 2001 coefficient by itself established no unconditional lower bound. "
        "We use 2010, when the required lattice became available. In [70D](README.md#70d) "
        "the calculation needs two normals. The 71D theta series does not give that count.",
        "",
        "## Sign-code comparisons",
        "",
        "Replace each binary word by signs scaled by 1/√d. Distance h gives inner product "
        "1 − 2h/d, so h ≥ d/4 suffices. Fixing a majority bit and deleting that coordinate "
        "keeps at least half the words without reducing their distances. See "
        "[62–63D](#short), [90–96D](#z8) and the [96D comparison](#ers96).",
        "",
        "## Source notes",
        "",
        "The links below point to the evidence for each group of values. "
        "[Leaps in Bounds](https://github.com/daniel-munro/leaps-in-bounds/blob/main/literature/bounds/kissing-number.csv) "
        "helped trace the 1–24D literature. Further checks used "
        "[Cohn’s table](https://dspace.mit.edu/handle/1721.1/153312), "
        "[the lattice catalogue](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/neb72.html) "
        "and the [dated reviews](SOURCES.md).",
    ]
    for r in sources:
        if r.kind == "elementary":
            continue
        values = list(r.values())
        if len(values) > 24:
            a, b = values[0][0], values[-1][0]
            dims = f"[{a}D](README.md#{a}d) through [{b}D](README.md#{b}d) &emsp; [All counts](literature.csv)"
        else:
            dims = " &emsp; ".join(f"[{d}D](README.md#{d}d) {n:,}" for d, n in values)
        notes = re.sub(r"\[([^\]]+)\]\((https://arxiv\.org/[^)]+)\)", note_citation, r.notes)
        lines += ["", f"### {r.id.upper()}", "",
                  f"**[{source_label(r.credit, r.source)}]({source_link(r.source)})** ({r.when})<br>{KINDS[r.kind]}, {r.method}",
                  "", dims, "", notes]
    lines += ["", "[Dimension index](#dimension-index) &emsp; [Update instructions](SOURCES.md#updating-the-history)"]
    return "\n".join(lines) + "\n"
