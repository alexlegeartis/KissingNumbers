# Rebuilding the central sections in 26 and 27 dimensions

No record improvement is claimed. The comparison targets are Rustem Takhanov's 201,212 in [26D v0.2](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2) and 210,108 in [27D v0.1](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). The public origin was read at `eac0b10a86dfd404bd59f0a3b51b24c55f313040`. This campaign rebuilds small sections and does not retry the archived linear tail projections or owner-edge retractions.

**No new kissing-number lower bound.** The 26D construction equals the benchmark. The 27D result is a scoped obstruction, not an upper bound on the kissing number.

## A 26D code with 104 independently movable points

[The witness](slack26.json) replaces all 104 original chamber points together. It keeps Takhanov's 200,864 exterior points, 20 signed axes, and 224 signed tetrad points. Every unit dot product involving a replacement and a distinct point is at most **0.49801**. Each of the 104 new points may therefore move independently by a chord of length at most **0.0009** on the full unit sphere in R²⁶, not merely in its old five-coordinate chamber or the ten-coordinate kernel. A dot product can increase by at most 0.0018, by Cauchy–Schwarz. This gives an explicit open family of labelled completions of dimension **2,600** with fixed stock. Different completions need not all be inequivalent, but each isometry class meets the family only finitely many times, since 26 fixed independent points determine an isometry once their images in a given finite code are chosen. The displayed certificate itself has an irrational dot with a fixed axis, whereas the pinned code's normalized Gram is rational. The count stays **201,212**.

The discovery step first sought tangent directions reducing active contacts, then optimized the clearance of all 104 rows together, including all cross-chamber pairs. The certificate stores integer directions. In the 26D frame a row `a` denotes `a/||a||`, embedded in the ambient space using the frame rows divided by `sqrt(128)`. `slack26.py` verifies this exact geometry with integer arithmetic. It checks every exterior projection and all pairs involving a new point. The unchanged points inherit the pinned certificate.

## 26D exclusions for complete layers and partial trades

- **Complete support layouts.** `layout26.py` finds 70 eligible four-coordinate signed-tetrad supports and eight eligible five-coordinate supports for the published 26-row template. Every signed permutation of the template is valid on each of the eight supports. Two complete blocks are compatible exactly when their supports intersect in at most two coordinates. In particular, the template-template overlap test exhausts all relative signed orders on three, four, or five common coordinates. A weighted clique search proves at most 328 points in complete blocks, with 20 signed axes on top. The incumbent attains 348 in the kernel. This is not a bound for partial blocks or arbitrary codes.
- **Fixed exterior, partial trades.** At primitive integer height 5, 398,944 signed directions pass the 26D exterior and the 20 fixed axes. Exactly 76,360 nonincumbent directions have at most seven other blockers. I checked 1,958,955 blocker windows, including 1,942,190 actual clique tests, with no gain. A window is either one donor's full blocker set or the union of two intersecting donors' sets, of size at most seven. Within each window all compatible subsets of all donors priced by that window are allowed.
- **Paid exterior, partial trades.** At height 6, permitting depletion of the 64 two-row exterior profiles as well as removal of section rows, there are 36,399 nonincumbent directions with a total toll of at most four. The 24,418 completed windows of that size leave no positive trade. This run pays both individual points when a donor crosses a two-row profile. No more expensive profile can be crossed.
- **Reoriented chamber trades.** At height 5 there are 37,664 directions with at most one fixed tetrad blocker. All four chamber orientations may be chosen independently, with 3,840 options per chamber. Every direction costs at least one original point even under that freedom. I also exhausted two-donor trials with at most one deletion. The compatibility and common-orientation prechecks left 694,400 pair tests, and none had a shared one-row payment. This keeps all axes and the exterior. It does not prevent three or more donors sharing a larger payment.

## The 27D section is collectively locally jammed with its exterior fixed

**All 476 points are pinned in the full ambient R²⁷**, not merely inside their 11-coordinate section. Fix the 209,632 exterior points of Takhanov's 210,108-point code. In some neighborhood of the original section, every feasible motion of the 476 remaining points is stationary. This is a local theorem. It does not exclude adding points without moving existing ones, larger replacements, or moving exterior points.

[The exact replay](pin27.py) pins **92, 64, 212, and 96** points in successive stages. Each certificate for a row `x` writes `1000 x` as the sum of 27 independent fixed contact normals plus a nonnegative rational combination of other fixed contact normals. The 27 independent normals have positive weight. A nonzero admissible infinitesimal tangent would have nonpositive dot with every contact and zero dot with `x`. The identity would force it to be orthogonal to the independent normals, a contradiction. This proves local isolation for one point under its already pinned contacts, by taking a normalized limit of displacements along any putative sequence of feasible nearby points. The stages do not depend on contacts with any other point in the same stage.

The remaining 12 points are the pure cuboctahedral poles. Each of the six signed axial tails has a fixed full body orthoplex. At a pole, contacts with opposite body vectors over each of its two nonzero tail coordinates force those two tangential tail components to vanish. The same contacts then force every body component of its tangent to vanish. Thus each pole has just one potential tangent scalar, on its missing tail coordinate. The 24 tight pole-to-pole comparisons have coefficient sum zero and rank 12. Summing forces all 24 inequalities to be equalities, and their rank forces all 12 tangents to vanish. The same normalized-displacement limit proves local isolation of the whole pole set. This leaves no infinitesimal or higher-order continuous route with the exterior fixed and the section kept point-for-point.

**Discrete check.** I also tested the three oriented tail planes at height 2 with axes fixed. In each chart 3,584 nonincumbent rays clear the exterior with at most seven other blockers. The 4,224 windows for each chart fail by counts alone. At height 3, in the 01 tail-plane chart I allowed both axes and all 128 cheap exterior rows to be paid for individually, with multiplicity-two projections forcing both payments when crossed. The resulting 4,392 nonincumbent rays give 4,820 windows, 20 needing clique tests. No gain.

## Grid and exchange arithmetic

Coordinates have squared norm 128 in the pinned certificates. A projected exterior normal `p` represents `p/4` in the unit section frame. The admissibility test for integer direction `a` uses `p·a <= 0` or `(p·a)^2 <= 4(a·a)`. The pair test for directions `a,b` uses `a·b <= 0` or `4(a·b)^2 <= (a·a)(b·b)`. In the 27D charts one tail plane is changed to diagonal coordinates. The remaining tail coordinate has weight two in the chart metric. In those two formulas every dot and norm uses that metric. The checker reconstructs the projected exterior and the original section and validates their compatibility before scanning.

“Height” means the maximum absolute coordinate in a primitive signed integer direction. The cap applies to individual removed source points, not to the number of distinct projected normals. The paid experiment holds every exterior profile of multiplicity greater than two fixed. Each of the 64 two-row profiles can be crossed by paying for both actual source points, once across all donors in a window. Axes can also be paid in this mode. The experiment neither bounds other heights nor excludes arbitrary real changes. A bounded nonlinear search is not an exclusion certificate.

## Replay

[Machine-readable results](results.json) record the completed panels and the two primary verifications. Python needs NumPy. The grid generator needs a C++17 compiler and OpenMP. Download these two public primary inputs into a scratch directory. The scripts authenticate both SHA-256 digests, and the 27D coordinate file is already archived in the repository.

- [`d26_certificate.npz`](https://raw.githubusercontent.com/k-nic/KissingNumbers/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d26_certificate.npz)
- [`d26_blocks.json`](https://raw.githubusercontent.com/k-nic/KissingNumbers/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d26_blocks.json)

From this directory, with `CERT` and `BLOCKS` pointing to the downloads and `RUN` to a new scratch directory:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8
python -B slack26.py "$CERT" "$BLOCKS"
python -B layout26.py "$CERT" "$BLOCKS"
python -B pin27.py
g++ -O3 -std=c++17 -fopenmp grid.cpp -o /tmp/kiss-section-grid
python -B sections.py "$CERT" "$BLOCKS" "$RUN" --height 5 --cap 7
/tmp/kiss-section-grid "$RUN/grid.input" "$RUN/rays_"
python -B cavities.py "$RUN" --max-cost 7 --workers 6
```

For the reorientation audit generate a separate run with `--height 5 --cap 1 --skeleton-only`, then substitute `python -B rotate26.py "$CERT" "$BLOCKS" "$RUN"` for the final command. Use `--dim 27 --tail-plane 01` (or `02`, `12`) for 27D and `--paid` for the exterior-payment experiment. On the project host pin compute jobs to `taskset -c 0-126` as described in [the project guidelines](../../AGENTS.md). Use a new run directory for each set of inputs. Never run these checkers with Python optimizations that disable assertions.
