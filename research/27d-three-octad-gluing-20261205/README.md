# Three-octad gluing in 27 dimensions

**Best new construction here, 199,244 points.** The comparator is [Takhanov’s 210,108-point 27D packing](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). The constructions in this directory begin with the Leech roots, independently choose which roots to replace, and share the same three added coordinates across three different octads. They do not inherit Takhanov’s midpoint or auxiliary layers.

## The three-octad structure

Partition the 24 coordinates into three Golay octads. In raw squared-norm-128 coordinates, the Leech roots split into three sets of 61,440 with squared block norms given by the permutations of `(64,32,32)`, three sets of 3,840 with the permutations of `(64,64,0)`, and three pure sets of 240. In each of the 61,440-point sets, fixing the two light projections leaves a 16-point orthoplex in the heavy block. The three roles consume disjoint roots.

In each octad the 240 light projections split into 15 frames of 16 points. Each frame consists of eight orthogonal antipodal pairs. The graph of light-projection pairs on any two octads is a disjoint union of 15 complete bipartite graphs `K16,16`. The frame labels match consistently around all three octads. Every midpoint from the three heavy roles lies in a triple of light-root frames. Two equal labels occur on its inherited projections, and a different label occurs on its replaced heavy projection. The census gives **630 label triples with 2,048 midpoint bodies each**, or **1,290,240 distinct bodies**.

A matched pair of light frames gives a 16-by-16 grid of sites. Sites in different rows and columns have nonpositive projection product. Their residuals of norm eight are automatically compatible. This reduces fitting one grid to row and column constraints. The checked [full grid](data/packet_197602.npz) uses every site, with **253 squares and three directed triangles**. A square replaces four Leech roots by eight lifts. A directed triangle replaces six roots by twelve lifts. This adds 1,030 points above the full Leech shell and twelve poles. Joining independently optimized grids remains the difficult step. The search that let all 11,520 sites rephase across the 45 grids with one selected body shape per site recovered 422 compatible squares, below the best sign-orbit pack.

## Verified constructions

| Witness | Points | Construction |
|---|---:|---|
| [Complete 256-site grid](data/packet_197602.npz) | 197,602 | All sites in a matched pair of light frames |
| [Mixed-octad assembly](data/trio_198844.npz) | 198,844 | Independently selected full Golay sign modules, over two heavy roles |
| [Triangle assembly](data/triangles_199228.npz) | 199,228 | Sign modules in one heavy role with square and triangle templates |
| [Triangle assembly plus axis splits](data/axis_199244.npz) | **199,244** | Eight exact four-for-two algebraic splits in addition to the triangle assembly |

The two integer assemblies were independently checked over all 19,769,368,746 and 19,845,798,378 unordered pairs respectively. The radical extension uses exact `a+b sqrt(2)` coordinates. The midpoint verifier checks every new–old comparison, with the retained Leech pairs inherited from their verified parent shell. The configurable C++ orbit search compares every relative group action over pairs of templates. The per-site grid and large-menu searches are heuristic. Their exported packings are checked separately.

## Axis rotations against the full 210,108-point stock

Over a light centre `w`, take one of its original body axes `u` of squared norm 64. Replace the owners `w±u` by a four-point orthoplex in the plane spanned by `u` and a unit vector `e` in the three added coordinates. For a fixed exterior row `(b,t)`, put `q=u·b`, `r=8e·t`, and `d=64-w·b`. The two independent directions of the orthoplex at angle θ require

```
|q cos θ + r sin θ| <= d
|-q sin θ + r cos θ| <= d
```

For `d>=0` and `2d²>=q²+r²`, these become a single linear inequality in `(cos 4θ, sin 4θ)`. The exact replay enumerates intersections of the resulting lines with the unit circle, using signed integer comparisons before squaring. Pricing is exact because a minimum number of violated inequalities occurs at one of these boundary intersections, unless the price is constant around the circle. Equatorial clearance outside the two owner roots follows by averaging their two constraints with coefficients that give the desired projected body.

- For all **276,480** choices with coordinate-axis tails, the angle-independent inequality leaves **2,432** cases. The full circle test eliminates all 2,432 against the fixed off-equator stock.
- Allow arbitrary off-equator deletions and consider cases with at most four unavoidable conflicts. The exact minimum price census is **768 at two**, **2,432 at 32**, and **1,024 at 36**. In the 768 cheap cases, the two owners are still present and the two axial rows at the unrotated angle are already in the incumbent. Enumerating all circle boundaries at the price of two finds no different orientation.
- The **24 rational oblique lines** with absolute coordinate patterns `(1,2,2)/3` or `(0,3,4)/5` give **2,211,840** choices of site, axis and tail line. Every choice already has at least five individually unavoidable blockers, independently of the rotation angle.

These are statements for the specified site centres, original body axes, and tail line families. They do not constrain rotations of two body axes together or moves of the centre itself.

## Independent changes to the three body amplitudes

Among the 1,290,240 midpoint bodies, **294 fresh bodies** have both owners already omitted by Takhanov and a body absent from his midpoint layer. For each of these, I permitted all three body amplitudes to vary independently and every real 3D tail. The whole six-coordinate section is a polytope cut out by the literal 210,108 rows. With nonnegative body coefficients, the componentwise maximal constraints for each fixed exterior tail suffice. An exact dyadic box argument excludes any norm-128 point in **all 294 sections**, using 516,730 boxes. This leaves body directions within individual octads fixed.

To test a simultaneous exchange, I released the literal blockers of the two cheapest native signed seeds for every section. All 588 numerical vertex sweeps stayed at or below squared norm 128 within roundoff. The exact follow-up pooled those **588 seed rays** and **13,248 omitted Leech roots**, allowing arbitrary original deletions. The verified blocker matching covers 13,568 of the 13,836 candidates. Alternating reachability leaves four components with 192, 192, 244, and 152 candidates. The exact cardinality model attains zero net gain in each. This closes the whole finite pooled bank, including arbitrary simultaneous choices of restored roots. It leaves larger guard releases and changed within-octad directions open.

## Reproduction

Use the CPU affinity in [AGENTS.md](../../AGENTS.md). NumPy, SciPy and Numba are needed for generation. The final finite-bank models also use OR-Tools. The independent midpoint verifier needs only NumPy and the bundled Leech generator. From the repository root:

```sh
taskset -c 0-7 env OPENBLAS_NUM_THREADS=7 OMP_NUM_THREADS=1 \
  python research/26-27-network-fold-20261204/verify.py \
  research/27d-three-octad-gluing-20261205/data/*.npz
```

From this directory, set `RUN` to a scratch directory and `PIN` to the bundled `../dim27_discrete_20261121/data/d27_certificate.npz`.

```sh
python prepare.py "$RUN/stock.npz"
python packet.py "$RUN/stock.npz" "$RUN/packet.bin" --census
python continuous_split.py "$RUN/stock.npz" "$PIN" "$RUN/cheap.json" --mandatory-cap 4
python cheap_audit.py "$RUN/stock.npz" "$PIN" "$RUN/cheap.json"
python continuous_split.py "$RUN/stock.npz" "$PIN" "$RUN/oblique.json" --oblique --mandatory-cap 4
python sections.py "$RUN/stock.npz" "$RUN/sections" --exact
python paid_sections.py "$RUN/stock.npz" "$RUN/paid.npz"
python charge.py "$RUN/stock.npz" "$RUN/paid.npz" "$RUN/charge.npz"
python alternating.py "$RUN/charge.npz" "$RUN/components.json"
python alternating_solve.py "$RUN/components.json" "$RUN/result.json"
```

The orbit generation uses `orbits.py`, the compatibility builder `encode.py`, and `search.cpp` with C++20 and OpenMP. `packet_search.cpp` fits a single grid and `packet_export.py` exports it. Neither search is part of the proof of the archived coordinates.
