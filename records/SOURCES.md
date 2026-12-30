# How the lower-bound history is counted

For upper bounds, see the [integer decreases](UPPER.md) and [their sources and scoring rules](UPPER_SOURCES.md).

[History in 1–96D](CHRONOLOGY.md) &emsp; [Contributor totals](README.md#spheres-added) &emsp; [By dimension](README.md#by-dimension) &emsp; [Race events](events.csv) &emsp; [Race sources](reports.csv)

The race starts with the [first repository release on 30 August 2026](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd). It covers lower bounds in 9–96D. The [figure](lower-bounds.svg) zooms in on 11–48D. The history includes outside advances even where this project has no registered construction, such as 19D and 21D.

## Scoring

The [main comparisons](../README.md) start a separate count in each dimension just before the first strict project improvement. The [lower](lower-shares.csv) and [upper](upper-shares.csv) exports give each contributor’s share over that interval. Gain compares our best with that starting value. Share counts only the steps credited to us, divided by the entire change through the latest record. The denominators differ from those in the full race below.

The last strict improvement determines whose value appears in bold. A later *matched* result earns zero spheres. In [26D](README.md#26d), Rustem Takhanov reached 201,236 on 8 December. This project matched it on 27 December and retained credit for its earlier 2,520 spheres. In [18D](README.md#18d), this project reached 8,358 first and Kevin Li matched it later.

For example, the [32D](README.md#32d) race begins at 346,432. By the first project increase, Lin had reached 352,320. From there, 79,480 of the 79,528 additional spheres came from this project. A match at 431,840 earned zero.

Each dimension starts at its own opening bound. A valid report of `n` points earns `max(0, n − previous best)` spheres. The next comparison uses the best valid count seen so far, regardless of who posted it. A later improvement leaves earlier credit intact. A tie, a lower result or a withdrawn claim earns zero and leaves the comparison unchanged.

For example, the [25D history](README.md#25d) goes from 197,586 here to 197,595 by Takhanov and 197,600 by Ma. Our match at 197,600 earned zero. The move to 197,601 earned one. In [27D](README.md#27d) the last move here to 210,108 likewise earned zero, while earlier contributions still count.

* For each dimension, all credits add up to the latest bound minus the opening bound. The gain percentage divides that difference by the opening bound. The five bars rank these percentages within 11–48D.
* The markers identify the last strict increase. The contributor table adds **all** strict increases. Its shares use the sum of those increases in the plotted dimensions. A team receives one credit for a shared result.
* Dimensions are independent problems. Adding their gains is a way of tracking work. The totals depend on the date range, starting comparisons and reports found. They cannot establish worldwide priority, mathematical difficulty or optimality.

## Opening comparisons

The recorded comparison column in the [current table](../README.md#results-and-construction-history) changes as new papers appear. The race keeps an earlier starting point.

| Dimensions | Starting evidence |
|:--|:--|
| 9–48 | Henry Cohn’s August table, transcribed in [`common/published.py`](../common/published.py). The [August code audit](../verifications/closed/dim32-44-ers-audit/) raises the starting comparisons in 32–34D and 37D. |
| 40–47 | Apply the stronger pre-launch results in [Dorofeev, Sun and Wang v4, §5](https://arxiv.org/html/2607.20359v4#S5) and the [historical cross-section notes](../HISTORY.md#record-status-and-retained-results). This includes 12,309,600 in 46D and 23,766,960 in 47D. Reproducing either earns zero. |
| 49–64, 72–91 | Use the [direct sums](CHRONOLOGY.md#direct-sums) in [`floor_for`](../common/published.py), the ERS result in 64D and Nebe’s Γ₇₂ in 72D. In 62D and 63D the [published sign codes](../verifications/improved/dim62-63-ers-chain/) already give 2²⁶ and 2²⁷. |
| 65–70 | Apply the [four-coordinate layers](CHRONOLOGY.md#four-coordinate-layers) with the known quadruple packings. They beat all six direct sums. The [qualification about priority in 70D](../HISTORY.md#record-status-and-retained-results) still applies. |
| 71 | [Kok Seng Chua](https://oeis.org/A064163) recorded 2,603,658,750 in 2001 for the section of a then hypothetical lattice. [Nebe v1](https://arxiv.org/abs/1008.2862v1) supplied the lattice in 2010. The first release matched this count. The two [November improvements](README.md#71d) earn 19,997,538. |
| 92–96 | Apply the [2001 nonlinear code and its shortenings](../common/source_review_20261028_z8.json) retrospectively. In 96D use the stronger [derived Edel–Rains–Sloane comparison](../verifications/improved/dim88-96-z8-golay/#attribution-and-comparison-scope) of 141,736,018,112. Only 426,344,448 points of the October construction exceed that comparison. |

The generated [CSV](events.csv) gives every numeric starting value in an `opening` row, including dimensions with no recorded increase.

## Chronology and attribution

[The builder](build.py) reads construction counts from `RESULTS.md` and the original `README.md` tables throughout the history reachable from `HEAD`. Generated comparison rows never create new events. It keeps the first appearance of each new repository high, using Git committer time in Moscow (UTC+3) as a proxy for release time. Repeated table edits, merges and temporary reversions add nothing. Some results, such as [660,280 in 38D](../verifications/improved/dim38-binary-square-cosets-660280/), first appeared in the README alone.

[`reports.csv`](reports.csv) supplies PRs, external publications and documented intermediate bounds missing from those two tables. Each row links to its evidence. A date without a time has day precision. A date marked *documented* uses the earliest comparison found here when the original release time is unclear. Day-only reports precede timed reports that day. At equal times the listed checkpoints run in file order before the Git table update. Several stages in one release can therefore count as several increases, with the same combined credit. Unpublished search trials and individual subsets of a construction are outside this history.

* The two main Git names, `Alex Kravatsky` and `alexlegeartis`, use the spelling in [CITATION.cff](../CITATION.cff). The [verification index](../verifications/README.md) describes the September work in 25–31D as joint with H. Cohn and B. Lindow. The rankings group those increases with the solo results under **This project**. Individual steps retain their original bylines. The Carder + project lift comparison in 38D is a separate outside result. The [30D layer history](../verifications/superseded/dim30-sqrt2-layer/) and [frame history](../verifications/improved/dim29-30-frame-layer/) preserve several steps between commits.
* Ben Lindow opened [PR #1](https://github.com/alexlegeartis/KissingNumbers/pull/1) on 22 September at 04:39 Moscow time. At that point 201,566 beat 201,509 by 57. The next two repository results, 201,553 and 201,557, were already below it. The [adoption note](../contributed/dim27-joint-optimised-two-layer/) instead measures the nine-point difference at integration on 27 September.
* [Yang et al. v1, Table 1](https://arxiv.org/html/2609.35051v1#S1.T1) and [Lin’s comparisons (v1)](https://arxiv.org/html/2611.03682v1#S1.T1) supply earlier outside bounds. ERS denotes the construction of Edel, Rains and Sloane. Combined labels identify the inputs, including [Smart’s octads in 40D](../verifications/recovered/dim40-smart-ers/) and [Carder’s octads with Kravatskiy’s square lift in 38D](../verifications/improved/dim38-carder-octads-star-root-662540/). They need not imply joint authorship.
* [Kamenetsky v1, Table 3](https://arxiv.org/html/2611.01906v1) lists thirteen values in 49–61D. Earlier repository releases had already passed all thirteen on the date of the first preprint. The observations remain in the CSV.
* [The dated review](../HISTORY.md#record-status-and-retained-results) covers the October and November PackingStar releases, Takhanov’s versions and the December updates. The linked release times place Ma’s 32D and 41D bounds before Kremer’s equal counts. Cohn’s attribution for those entries differs. The history follows the earliest dated report found.
* Joshua Smandych’s [PR #6](https://github.com/alexlegeartis/KissingNumbers/pull/6) and [its update](https://github.com/FusionSandwich/KissingNumbers/tree/e78b9ff9f65e7d523a6d5a3ead8557ca010351ac/contributed/dim53-56-p48p-joint-ownership) count on 27 December. The first submission adds 39 points in 51–53D and the update adds 2,826 in 53–56D. A closed PR can still establish a public bound.
* The [first LoopOPT comparison](../verifications/improved/dim31-35-e8-exchanges/), [revised archive](../verifications/improved/dim33-35-e8-partial-triangles/) and [later revision](../verifications/improved/dim33-35-e8-joint-exchanges/) are separate observations. In [35D](README.md#35d) the last reported 482,204 was already below 486,564.
* The [43D certificate history](../verifications/improved/dim41-46-p48-heads/43_CERTIFICATION.md) excludes the undocumented 2,911,990 target. The [60D signed-owner correction](../verifications/improved/dim60-p48-n12-blockers/) replaces 58,664,259 with 58,664,184. The [Γ72 counterexamples](../research/gamma72-distance-20261229/) invalidate the affected 77–85D sequence. Scoring resumes from the last unaffected comparison in each [rebuild row](../verifications/improved/dim77-85-gamma72-rebuilt/claims.json), then includes the [extra triples](../verifications/improved/dim77-84-gamma72-extra-triples/).
* In 45D, [Yingying Yu’s first report](https://github.com/YUYING07/LoopOPT/blob/b09c9f1772ee7ac9a811a730c6bdb40ef839b9e3/assets/kissing-numbers/45D/README.md) and the [LoopOPT certificate](https://github.com/YUYING07/LoopOPT/releases/tag/kissing-45d-7672849) document the step from 7,672,846 to 7,672,849. The [eleven lines](../verifications/improved/dim45-eleven-lines/) add the next 19 points in the record history.

## Updating the history

Use a full Git checkout and Python 3.10 or later. Regeneration is offline and uses the standard library.

Earlier evidence lives in [`literature.csv`](literature.csv). Use the date precision the source supports, a unique alphanumeric identifier and one of the evidence types in [`timeline.py`](timeline.py). Entries with the same date follow file order. Rebuild after a correction. The last pre-race bound must agree with the opening value independently calculated in [`build.py`](build.py). Investigate any disagreement before changing a comparison.

1. For a repository improvement, commit the updated tables in [RESULTS](../RESULTS.md) and [release comparisons](../RELEASE_COMPARISONS.md) first. The next build reads that commit and links to it. Review attribution if the committer is reporting someone else’s work.
2. For an outside advance or an earlier checkpoint, add a row to [`reports.csv`](reports.csv). Give the date or `YYYY-MM-DD HH:MM:SS` in Moscow time, credit, short reference, stable source URL or path relative to this directory, and space-separated `dimension=count` entries. Use a `By ` prefix on the reference for a first observed comparison. Keep related stages in chronological order.
3. For a correction, record the reason and source here, update the affected rule in [`build.py`](build.py) and add a regression case in [`test_history.py`](test_history.py).
4. From the repository root, regenerate and check the generated files.

```sh
python3 records/build.py
python3 records/build.py --check
python3 -m unittest discover -s records
```

The builder compares the history with both current tables, checks numeric outside records in historical README rows and checks the dated Cohn and LLMCoSolver snapshots. Review [the historical guide](CHRONOLOGY.md), [the timelines](README.md), [the full data](chronology.csv), [the race data](events.csv) and [the figure](lower-bounds.svg) together. The checks cover recorded counts and attribution rules. The [verification guide](../RESEARCH_GUIDE.md) covers the geometry.
