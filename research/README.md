# Research campaigns

[Browse every research directory by method, dimension or status](CATALOG.md) · [Current bounds](../BOUNDS.md) · [Reproduction guide](../REPRODUCIBILITY.md)

This page highlights selected studies. Each dated comparison uses the evidence available at the time.

## Independent triangle orientations in 32D

[The 431,824-point family](dim32-independent-triangles/) contains $2^{1056}$ noncongruent antipodal examples and over $2^{2107}$ noncongruent examples with trivial symmetry group. For each member, [keeping 98,328 specified points](dim32-independent-triangles/completion.md) rules out any gain by replacing the other 333,496 on a refined shell of 5,202,169,910,043,264,960 vectors.

## A three-block bound in 32D

[An E8 block and two Coxeter–Todd blocks](dim32-e8-ct-bound/) allow at most 430,562 points on the squared-norm-12 shell at minimum squared norm 4 in each block. This falls 1,262 short of the four-block construction. The direct ternary quotient rule gives an upper bound of 237,624.

## Two block constructions in dimensions 36–40

[Four E8 blocks and three Coxeter–Todd blocks](dim36-40-block-rebuild-20261227/) give two saturated 36D lattice-shell configurations of sizes 533,592 and 508,194. The package checks a restricted orbit maximum and extends the three-block construction to dimensions 37–40. The registered bounds stay unchanged.

## Constructions in dimensions 89–96

[Signed heads, multiple ternary phases and six-row replacements](../verifications/improved/dim89-96-heads-and-rows/PROOF.md) give eight lower bounds above the 25 December comparison. The [witness package](../verifications/improved/dim89-96-heads-and-rows/) checks the changed layers with Python and C++17 and retains the parent geometry as an explicit premise.

## 12 December updates to the Takhanov searches

[Independent exchanges and segment exclusions](26-30-switch-families-20261212/) give at least 2⁴⁴, 2³⁵, 2¹⁸² and 2²⁴¹ inequivalent configurations at the published counts in 26D, 27D, 29D and 30D, respectively. A separate set of exchanges reduces contacts in all four dimensions. The package includes an exporter and exact checks. The [earlier midpoint proof](26-30-midpoint-obstruction-20261212/) concerns the four unmodified sources.

## 4–5 December campaigns in 26D and 27D

- [Head retiling](26-27-head-retiling-20261204/) and [multiscale rebuilds](26-27-multiscale-rebuild-20261204/) archive distinct benchmark-size witnesses, exact finite-pool exclusions, and tests of coordinated changes to the exterior.
- [Shell redesign](26-27-shell-redesign-20261204/) and [midpoint-network folds](26-27-network-fold-20261204/) test alternative carriers and larger-dimensional midpoint imports. The folded 27D witness reaches 209,572 points.
- [Variable fibres](27d-variable-fibres-20261205/), [signed midpoint blocks](27d-joint-midpoint-blocks-20261205/), and [joint square imports](27d-joint-square-import-20261205/) give distinct checked 210,108-point configurations and scoped exclusions for the tested exchanges.
- [Contracted seams](27d-contracted-seams-20261205/), [eight-dimensional anchors](27d-boundary-propagation-20261205/), and [mobile Leech cores](27d-mobile-core-20261205/) give exact modules and record the cost of combining them with the surrounding layers.
- [Three-octad gluing](27d-three-octad-gluing-20261205/) and [mobile light frames](27d-mobile-grid-20261205/) build a separate 199,462-point assembly. The latter also gives a 21-point gain over its original-coordinate control in a 48-site patch. The [square-frame screen](27d-square-frame-screen.py) checks which imported square inventories pass the geometric test used in these experiments.

These packages add research witnesses and restricted results. The registered comparison remains 201,214 in 26D and 210,108 for Takhanov’s 27D configuration.

## 3 December benchmark families

[26D and 27D benchmark ties and exchange bounds, 3 December](takhanov_26_27_20261203/) gives exact coordinate families of sizes 201,212 and 210,108, an 80-parameter deformation in 26D, and at least 84 noncongruent antipodal 27D codes. The package also proves that the capped five-dimensional replacement block has maximum size 26.

[32–35D coded-layer search](32_35_coded_layer_search_20261122/) records the exact 33D signed refill and a coordinate-weight obstruction for two larger binary codes.

[Discrete exchanges in dimensions 25–31](low_dimensional_exchanges_20261122.md) give **248,506 in 30D**, a gain of 90.

These packages preserve construction searches, exact certificates for restricted
families, and checks of published constructions. The November 13 campaigns
improve 69D first by 7.8424% and then by another 0.377%, strengthen code layers
in 61–67D, reclaim 30D and 31D against PackingStar, and add smaller gains in 36–37D, 49–60D and 68D. The November 12 campaign
improves 28D and 29D over PackingStar's November 11 release. The November 4 algebraic
campaign improves 27D and 31D; the 43D packages record a separate discovery and
its reproduction by the engine. The earlier lower-dimensional campaigns below
produced no new kissing-number lower bound. Registered constructions remain in
[`../verifications/`](../verifications/) and [`../RESULTS.md`](../RESULTS.md).

## 21–22 November discrete 27D search

The [27D checkpoint](dim27_discrete_20261121/) replays Takhanov's 210,108-point
certificate and records exact exclusions for native fibre exchanges, the
integer kernel, head-frame changes and two-code fusions. It includes a finite
Barnes–Wall refill model for an additional fibre class. The November 22
search constructs at least 283 non-isometric configurations at 210,108. It
checks all 452,088,000 Leech contact midpoints against every one of the
2^32 midpoint switch assignments and exhausts signed one-fibre trades.
The search found no larger configuration.

## 14 November continuation in 26D and 27D

[The continuation checkpoint](26_27_continuation_20261114/) preserves new
midpoint catalogues, complete contact-square enumerations, individual-point
and cycle searches, and joint head/midpoint models. No improvement over
201,180 or 209,862 has been obtained. It includes hash-pinned inputs, an
independent geometry checker, and a replayable reduced 27D finite-union search.
The preceding [exact finite-pool exclusions](26_27_exchange_exclusions_20261114/)
remain separate from these continuation receipts.

## 13 November PackingStar attack in 26–31D

[The new campaign](reclaim_26_31_20261113/) gives **248,084 in 30D** and
**251,395 in 31D**, 92 and 141 above PackingStar's November 11 release.
A reassembled 2,564-point Leech–Sloane module exposes the required E8 equator;
a 1,356-point section with partial fibers supplies 30D, and an individually
selected 2,559-point module subset supplies 31D. Complete exact geometry and
independent integer reconstruction and exchange proofs are portable in the
[30D](../verifications/improved/dim30-leech-sloane-section/) and
[31D](../verifications/improved/dim31-leech-sloane-module/) packages.
The earlier 248,020-point Barnes–Wall certificate is retained. The campaign
corrects the rational-coordinate premise, records bounded searches and exact
restricted exclusions, and gives a [concrete next strategy](reclaim_26_31_20261113/STRATEGY.md).
The remaining target dimensions are 26D and 27D.

## 13 November continuation in 32–48D and 61D upward

[The continuation campaign](dim32plus_continue_20261113/) combines exact
Coxeter–Todd orbit exchanges, larger compatible code-support sign families,
and a D7 extension of the Gamma72 population model. The resulting proof packages
register new bounds in 36–37D and 61–69D. Independent profile and geometry
checks establish **471,886,208 in 68D** and **746,325,051 in 69D**; the two lower
dimensions gain nine points each. The research notes also record the bounded
normal-system, affine-slice and scalar-head searches that found no improvement.

## 13 November campaign in dimensions 32 and above

[The 32+ campaign](dim32plus_20261113/) proves **743,522,304 in 69D**, an
increase of **54,069,382** over the preceding repository certificate. Ten
Gamma72 slices replace four normal coordinates with one adjustable coordinate;
two independent exact proofs certify population and geometry. Signed P48
classes give twelve further improvements in dimensions 49–60. The campaign
records the unsuccessful 32–48D and neighboring Gamma72 searches with their
finite scope and time limits. The proof packages retain the published parent
lattice minimum, population and design inputs where used.

## 12 November PackingStar comparison and construction campaign

[Reclaiming 26–31D](reclaim_26_31_20261112/) gives **222,120 in 28D (+16)** and
**231,776 in 29D (+2)** over the pinned November 11 release. Complete finite
geometry, independent direct-integer changed pairs and source reconstruction
establish both results. At that date the other four target dimensions remained below that
release; the November 13 campaign subsequently reclaimed 30D and 31D. Larger-radius, support, module and joint-deletion experiments are
recorded with their exact scope; the best alternate 31D Barnes–Wall seed has
251,244 points, ten below the source. Substantial gains remain open. See the
[concrete larger-gain strategy](reclaim_26_31_20261112/STRATEGY.md).

## 5 November lower-bound search

- [Signed equators and coupled 13D search](signed_equator_20261105/) gives a sharp restricted-family equator proof, a source-specific saturation result, a complete fixed-alphabet scan and joint point-level searches. No new lower bound is claimed.
- [Weighted-shell and mixed-rotation 15D search](weighted_shell15_20261105/) records a complete fixed-source integer-shell scan and a checked individual-point exchange pool. No new lower bound is claimed.

## Certified construction improvements

| Package | Outcome and scope |
| --- | --- |
| [Algebraic completion](algebraic_switches_20261104/) | 209,825 in 27D (+18) and 251,196 in 31D (+8). Complete explicit coordinates, every unordered pair and independent direct-integer changed pairs; no lattice-minimum or unenumerated-population input. |
| [43D original discovery](43d_head_exchange_20261104/) | 2,919,785 points (+3) from finite body/head exchanges. Both exact representations retain the documented P48n and population inputs. |
| [High-dimensional engine campaign](highdim_characters_20261104/) | Independently reproduces all three 43D exchanges through a generic operator; also records negative 33–35D, 39D and 40D searches. Seeded discovery replay, distinct from held-out search. |

The source comparisons are dated and limited to the checked sources. Exact
geometry does not certify worldwide priority. Historical certificates and
campaigns are retained unchanged.

The later [partial-orbit continuation](partial_orbits_20261104/) adds individual
sign phases, shared deletion costs and new rational image families. Its finite
17D, 27D and 29D–31D searches have no further improvement; the large 17D
optimizations remain unresolved after their time limits.

## Lower-dimensional campaigns and controls

| Package | Main outcome |
| --- | --- |
| [12D quaternionic campaign](dim12_quaternionic_20261104/) | An exact three-parameter 840-point family and an exhaustive ceiling for a specified whole-cell ansatz; the verified lower bound remains 841. |
| [12D paper audit](dim12_paper_audit_20261104/) | Exact certification of the published 841 decimal rays, an alternative bridge system, and a 48-system outside the paired-floor ansatz. |
| [12D contact campaign](dim12_contact_20261105/) | Exact local exclusion neighborhoods around two invalid 842-point near-misses, with discovery and recovery controls. |
| [17D and 20D campaign](compute17_20_20261104/) | An exact 19448-point ceiling for the saved finite 20D profile family; searches retained 5730 in 17D and 19448 in 20D. |
| [19D and 21D campaign](compute19_21_20261104/) | Independent reconstruction of Li's 12460- and 31560-point configurations and unsuccessful broader searches. |
| [Structured 21D campaign](attack21_structured_20261104/) | Verified recovery, nonlinear examples, exact local trade barriers, and rational bounds conditional on retaining specified holes. |
| [21D upper-bound certificate](upper21_certificate_20261104/) | An exact interval of 960–971 per component in the full line-profile family, plus an exact feasible pair-moment relaxation at 971. |
| [Nonclassical 13D seeds](coupled13/) | Exact 1,154-point controls and coupled searches; no 1,155-point witness. |
| [Partial-orbit 17D campaign](mixed_tier17_20261104/) | Coupled flat-coset, tier and equator searches, including asymmetric height choices; scoped negative certificates and no new bound. |
| [Character-family campaign](character_families_20261104/) | A robust rational 19D 12,460-point control and coupled 17D/19D/21D searches, without improvement. |
| [Exact orbit controls](orbit_controls_20261104/) | Known 17D, 18D and 22–24D configurations constructed and independently replayed through the engine. |
| [Unified discovery campaign](discovery_campaign_20261104/) | Archived group/ring/support searches and source reviews; no new bound in that campaign. |
| [Construction-search continuation](sol_discovery_20261104/) | Separate 1–24 held-out measurement and finite 13D/14D/31D search pools; no improvement in this earlier continuation. |

The integrated current-source controls cover 19 of the 24 target dimensions.
The separate held-out catalogue matches ten targets using formula controls
and support search; actual support search matches 4D, 7D, 8D and 9D. Replaying
a known configuration is not credited as discovering a new record. See the
[coverage matrix](discovery_campaign_20261104/coverage_1_24/) and
[construction-search contract](../discovery/docs/CONSTRUCTION_SEARCH.md).

The package READMEs state each result's scope and attribution. An exclusion in a
fixed family, a solver timeout, or an invalid numerical candidate does not bound
the unrestricted kissing number.

## Replaying compact evidence

From the repository root, the following checks use only committed inputs,
Python and NumPy. They need no optimization solver, GPU, or search checkpoints:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 0-126 python research/upper21_certificate_20261104/verify_upper.py
taskset -c 0-126 python research/upper21_certificate_20261104/verify_relaxation.py
taskset -c 0-126 python research/attack21_structured_20261104/certify_halves.py --verify-only
taskset -c 0-126 python research/dim12_quaternionic_20261104/verify.py \
  research/dim12_contact_20261105/evidence/recovered841.npy
```

The following additional CPU checks use the pinned NumPy, SciPy, Numba and
threadpoolctl environment in
[`dim12_quaternionic_20261104/requirements.txt`](dim12_quaternionic_20261104/requirements.txt):

```sh
taskset -c 0-126 python research/compute17_20_20261104/certify_profiles20.py
taskset -c 0-126 python research/dim12_contact_20261105/local_certificate.py
```

These scripts may refresh their local result JSON files. On a host with a
different CPU layout, adapt the affinity while reserving at least one logical
CPU, as described in [`../AGENTS.md`](../AGENTS.md).

## Full campaigns and provenance

Each package documents its full replay, dependencies, seeds and budgets.
The 12D packages provide downloaders that check public input hashes before
using them. Their ignored inputs and large `runs/` directories must be restored
or regenerated for full campaign aggregation; the compact checks above do not
need them. The other campaigns similarly regenerate ignored graphs and native
executables from the saved inputs and source.

Manifests pin source and evidence bytes. Paths in result reports and numerical
run configurations record the original environment; cross-package paths in
the 21D manifests are relative to their package directories. Wall-clock search
budgets and parallel optimization do not guarantee identical trajectories.
