# Variable fibres, mixed heads, and midpoint phases in 27D

5 December 2026. **No larger verified packing.** The target is still strictly above [Takhanov's 210,108-point 27D construction](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). This campaign rebuilt variable-radius fibres, mixed two previously separate auxiliary body frames, and changed both sides of midpoint lifts independently. It also gives a head-independent exclusion for discrete recolouring of the old midpoint bodies.

## Exact mixed-head constructions

Retain the entire Leech and midpoint stock and the twelve poles. At each signed axial tail of length eight, the 48 auxiliary bodies form a signed orthogonal basis of the 24-dimensional body space. In two of the three axes, replace four orthogonal basis directions by a Hadamard transform mixing the octad coordinates with their 16-coordinate complement. This moves actual bodies between the two former support blocks. It preserves their orthogonality and norms.

The exact scan leaves **1, 229, and 289** choices of full orthoplex on the three axes, including the original bases. Different axes can be chosen independently since their tails have zero dot and their bodies have squared norm 64. This yields **66,181 distinct embedded configurations**, all of size 210,108. There are **184 different contact totals** within this family, giving at least that many isometry classes *within this family*. This is neither a new population bound nor a comparison with the full earlier families of 27D witnesses.

[mixed_family.py](mixed_family.py) verifies the archived [mixed frames](data/mixed_frames.npz) with **448,175,520 exact changed-body comparisons**. It also verified all **22,072,580,778** pairs of the minimum-contact configuration, with **424,418,658** contacts. The fast replay inherits the unchanged portion from Takhanov. The full replay needs only this repository and NumPy, and `--export PATH` writes that explicit packing.

## Why an axial refill cannot work by six-line recolouring

Keep the existing 13,248 midpoint bodies and both opposite tails for each, but allow wholesale tail recolouring over the six native lines through `4(±1,±1,0)` and their permutations. The heads, poles and retained equator can all be ignored in this obstruction. Consider a new point whose body lies on a whole contact chord connecting two of Takhanov's omitted Leech roots. The coefficients on the two roots are nonnegative and **sum to one**. In particular this is not a claim about contracted chords or interior points of higher-dimensional hulls.

The four paired blockers at the two endpoints give the known body-only gate. For a chord from `r` to `s`, let `u` be the largest product of `s` with an original midpoint partner of `r`, and define `v` symmetrically. Clearance requires `(64-u)*(64-v) >= 4096`. The two bounds on the coefficients force the midpoint for every survivor. Of **2,953,318 unused chords**, **186,726** reach this stage. Already used chords fail against their own old body, which has dot 96 with the entire chord. The original [fixed-chord replay](../dim27_released_chord_recolour_20261127/) used the axial head constraints for the final exclusion. Here the obstruction comes from the midpoint geometry alone.

- Form the graph of old bodies with raw product 64. Old tails along an edge must be perpendicular. Each native line has exactly one perpendicular partner in the palette, hence every connected component uses only the two lines of one coordinate plane, alternating by graph parity.
- For **every** one of the 186,726 surviving new bodies, two old contacts at raw 64 belong to opposite parities of a single component. The proposed new tail must be perpendicular to both. It is therefore along a coordinate axis. Its squared norm is 32.
- Every old body at dot at least 48 with the new body then forces its own component to use the plane perpendicular to that axis. Otherwise the worst tail dot contributes `16*sqrt(2)`, which is already too much.
- For each new body there are two such required components linked by old body products of at least 40 in **both relative parities**. Those components cannot use the same plane. For either flip between their two lines, one witnessed link would have parallel tail lines and raw dot at least `40+32`.

Thus **none** of the unused chords can contribute a new point under this discrete recolouring, even without any auxiliary heads. This does not assume the new tail is from the old discrete palette.

### A second gate for arbitrary continuous old phases

For **17,190** of the 186,726 midpoint bodies there is a separate exclusion allowing arbitrary real orientations of all old paired tails. Take two edges of the old product-64 graph. Both are orthonormal two-frames after normalizing their tails. The sum of the four squared cross tail products is `1+(n1·n2)^2` for the two unit normals to the planes. Bounding each cross tail product by its old body clearance therefore bounds the absolute dot of the two normals. Contacts against the candidate give lower bounds on the squares of its unit tail's projections on these normals. If the projection lower bounds force the two normals closer together than the upper bound allows, the candidate cannot fit. One easy instance is when all four cross body products are at least 48. Then each absolute cross tail product is at most one half, so the two normals are orthogonal and the two squared projection lower bounds must sum to at most one. The replay uses the more general comparison and evaluates the resulting square-root inequality with integer arithmetic.

A separate propagation gate starts with the old lines at body dot 64 with the candidate. Their lines must lie in the plane perpendicular to the candidate's tail. Two distinct lines in that plane force any shared orthogonal neighbour onto the candidate's axis. In reverse, when a shared orthogonal neighbour has body dot above 32 with the candidate, it cannot be axial, so its planar neighbours must all be parallel. The scan propagates these implications along the old orthogonality graph and checks the resulting equalities against the full body-dot bounds. It also checks simple planar packing contradictions, including four lines required to be pairwise at least 60 degrees apart in a half-turn.

The final tilt check handles an old line perpendicular to a known planar line. Its own clearance from the candidate bounds its out-of-plane tilt. Its projection direction is known, so a lower bound on the planar angle from a second line gives a lower bound on the squared product with that second line. The code compares that bound with the actual clearance, again in integers.

Together these checks exclude **160,678 of 186,726** candidate bodies while allowing arbitrary real orientations of the retained paired tails. **26,048** remain unresolved. The additional exclusions are 117,312 by propagation and 26,176 by tilt after the initial two-frame test. The planar triangle-inequality check on the resulting angle intervals gives no further exclusions. Every survivor has at least five old body contacts at dot 64.

## Constructive searches

- Variable-latitude refills of native fibres, including one or two new residuals replicated over 32 projections, and a separate sampled 3-for-2 search over the previously untouched, squared-projection-96 fibres. In a separate three-residual test that removed the 288 axial heads, the 32 copies of each extra residual collapsed toward one another at zero latitude. That does not give a new fibre or pay for the removed heads.
- Conic simplex relays replacing sets of three or four retained Leech roots, and free barycentric coefficients over omitted contact triangles and tetrahedra. The latter used the convex-body constraints to inherit clearance from the unchanged equator.
- Contracted and off-centre midpoint relays with old pairs moved together or with the two signs moved independently. Continuous hinge tests used the fact that a four-cycle of perpendicular tail lines can keep one side parallel while pivoting the other two lines independently.
- 150 exact two-source unions of the verified 26D algebraic configurations with Takhanov's 27D benchmark across rational tail planes. A separate mixed supplier pool allows local trades using points from multiple such planes and the auxiliary orthoplexes.
- A 13-point pole seed in the full 27D space. A 13-point pure-tail approximation is supplemented by a simplex of body offsets, then the 288 axial heads, 13 new poles and selected exterior guards are adjusted together.

No constructive search here gave a strict improvement. Failed numerical fits and time-limited graph searches are not exclusion certificates. [results.json](results.json) separates them from the exact scans.

## Replay

From this directory, set `RUN` to a new scratch directory. Use NumPy, SciPy and Numba. OR-Tools is needed only for the optional exchange-window search. Pin workers per [AGENTS.md](../../AGENTS.md). Use assertions in all replays.

```sh
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=1
python -B mixed_family.py --full
python -B phase_geometry.py "$RUN/phases.npz"
python -B axial_pool.py "$RUN/phases.npz" "$RUN/chords.npz"
python -B plane_gate.py "$RUN/phases.npz" "$RUN/chords.npz" "$RUN/discrete.npz"
python -B continuous_gate.py "$RUN/phases.npz" "$RUN/chords.npz" "$RUN/continuous.npz" --triangles --propagate
```

[plane_fusion.py](plane_fusion.py) reads the three verified 26D packs from their [certificate package](../../verifications/improved/dim26-ambient-guard-rebuild/). The optional extended owner-window search needs the earlier local donor pool as well as that fusion output. These local inputs are not needed by either exact theorem or the mixed-frame certificate.
