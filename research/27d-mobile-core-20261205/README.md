# Mobile cores and nonuniform growth in 27 dimensions

5 December 2026. **No new 27D record.** The reference is [Takhanov's 210,108-point coordinate certificate](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version1/certificates). This is a different branch from the fixed-radius and fixed-scaffold runs. Moving literal heavy Leech points, unpinning the replacement coordinates, and deciding which points to keep are all allowed to change the construction.

## A movable exterior that keeps its whole population

Write a heavy root as `(h,r,0)` across the octad, the 16-dimensional complement, and the three extra coordinates. There are 240 different anchors `h` of squared norm 32. Each carries 512 residual vectors of squared norm 96. Opposite anchors have identical residual sets. For distinct anchors the exact maximum residual product is 64 when the anchor product is zero, 48 when its absolute value is 16, and 96 for opposite anchors. Within one fibre the maximum product of distinct residuals is 32. This makes the problem of moving all 122,880 heavy rows a problem about 120 pairs of centres, provided the residuals are left alone.

Two exact moves are useful.

- Take the twelve sparse roots in an octad coordinate triple. Rotate that three-dimensional space into the three extra coordinates for those twelve fibres only. Distances inside the rotated set are unchanged. Against any unmoved zero-tail point, the larger of the two opposite-centre products can only decrease. All 6,144 shifted points remain in the packing.
- Take three disjoint triples of E8 root lines, where each triple can be oriented at mutual raw product −16. Give each triple its own extra coordinate. A rational centre takes the form `(p*h, T)` at numerator scale `q`, with `p=m²−2n²`, `q=m²+2n²`, and `T=16mn*e`. Opposite centres receive opposite tails. Within each triple, the centre product divided by `q²` lies in `[−16,16]` when `p²/q² ≥ 1/3`. Between different triples the tail product is zero. This moves 9,216 rows without deleting any Leech root.

The second move gives an exact [196,572-point whole-shell witness](data/whole_shell_9216_moved.npz), including all 196,560 Leech sites and twelve poles. Its changed-pair replay checked 1,769,135,616 pairs without a violation. This is a deformation of the entire shell, not a 9,216-point gain. If the octad and tail coordinate sign characters agree on a subgroup, the first move preserves that subgroup and can be used in a quotient optimizer.

## Growing the replacement layer

The previous branch stopped at 4,032 checked new points over 96 sites. Here I restricted its 32-element phase group to a 16-element subgroup whose three tail characters match three octad coordinates. This refactored the exact configuration into twice as many independently movable templates. The ambient optimizer varies every coordinate of each representative, including its direction in the octad, and optimizes the heavy-core angle jointly. It can leave out the pure E8 rows and the poles rather than treating them as permanent constraints.

| State | New points | Fixed/moved heavy floor | Whole count in this partial construction |
| --- | ---: | ---: | ---: |
| [Full repair of eleven templates](data/mobile_7392.npz) | 7,392 | 122,880, of which 6,144 move | 130,272 |
| [Mobile, 128 sites](data/mobile_5376.npz) | 5,376 | 122,880, of which 6,144 move | 128,256 |
| [Three extra templates, exact trimming](data/mobile_6960.npz) | 6,960 | 122,880, of which 6,144 move | 129,840 |

For the 6,960-row module, there were 7,392 nominal donors in 462 phase orbits. The nearest iterate cleared the core but had 74 incompatible pairs of donor orbits and one internally incompatible orbit. The finite mixed-integer solve discarded 27 of the 462 orbits, with no core deletions. The independent all-pairs replay checked **8,429,147,880** pairs with no violation. This is a finite optimum for that iterate, not an upper bound on the mobile shell. The additional templates came from all admissible Leech sign cosets preserving the warp, ranked by their actual intersections with the current packing. Geometry selected their directions and the final optimizer selected their populations.

A sparse tangent repair recovered all of the discarded donors. It first moved only the representatives incident to conflicts, keeping the other donor directions and the heavy warp constant. Rather than including every nearly tight heavy constraint in a single large linear program, it reintroduced constraints cut by proposed repairs and accepted only steps that improved the actual worst product. The resulting 11-template module has all 462 phase orbits and passes all **8,485,331,856** pairs of the 130,272-point partial packing. No heavy row is deleted.

A larger graft used 21 templates and 13,376 nominal donors. Its best initial ambient solve reached 0.500745, above the 0.5 limit. Removing the most crowded representatives redistributed the population to 12,016 rows without discarding any entire site. Neither nominal count is a certificate. In particular, some grafts with more nominal rows yield a smaller exact packing after incompatible donors and guard prices are charged. The `seeds` directory saves the explicitly unverified representatives and relative phase groups for further reoptimization. Their expanded floating coordinates are `representatives[None,:,:] * orbit[:,None,:]`.

A control with full coordinate motion but no core motion also reached 5,376 new points, keeping a 123,132-point floor. Thus the original 5,376-point failure was not evidence that moving the guards was necessary. The strongest demonstrated relaxation at that scale was freeing the donor coordinates. Joint mobility creates another legitimate degree of freedom, with a different exact packing at the end.

## Complete surrounding-layer checks

Around the 5,376-row mobile module, I solved the exact maximum independent set between the new layer and each of two individually compatible old rims, after fixing the heavy core. For the raw Leech rim and poles the answer is 196,572 and uses no new donor. For the pinned Takhanov rim, 12,676 old noncore rows already conflict with the displaced heavy points. The resulting exact union maximum is 197,432 and again uses no new donor. All pairs of both resulting codes were checked. These are exact exclusions for the two literal unions, not for other retilings.

The fully folded D3 core also permits a potential same-anchor midpoint. Once both opposite guard centres are included, any zero-cost midpoint of two moved owners must have the same head as both owners. On the full 90-degree fold its new tail must be perpendicular to that head. In the first tested D3 there are 34,560 distinct contact midpoints in each of twelve fibres. Their exact two-dimensional tail polygons have maximum squared radius 16, below the required 32. The entire continuous circle is thereby excluded for that fold. Three other disjoint A2 hinges were checked at 27 rational angle ratios using exact boxes in the three tail coordinates. No zero-cost same-head midpoint passes those boxes.

## Infinite radial comparison with the pinned stock

Holding only the non-equatorial stock fixed, group its rows by their 30 tail vectors. For a Leech ray `r`, let `M_j` be the largest raw body product with rows in class `j`. A point `(a*r,t)` has to satisfy `a*M_j + t*T_j ≤ 64`, with `0 ≤ a ≤ 1` and required squared norm `128*a*a + |t|² = 128`. These are four-dimensional bounded polytopes. Exact Cramer numerator tests over their vertices give squared norm at most 128, and equality only at `(a,t)=(1,0)`. This holds for all 35 profiles of the pinned stock and all 80 profiles of the alternate 96-head stock, including all absent Leech roots. Strict convexity extends the vertex test to the entire polytope. Therefore no ray-preserving substitution contributes a new point at any real radius while those added layers are fixed. [Pinned profile census](data/root_ray_incumbent.json) · [Alternate profile census](data/root_ray_alternate.json).

## Reproduction

Run in this directory with the CPU affinity in [AGENTS.md](../../AGENTS.md). Use a new scratch directory `RUN`. The verifier compares positive ray products with 128-bit integer arithmetic. Run `--changed-only` to omit the known fixed prefix from the all-pairs replay.

```sh
export OPENBLAS_NUM_THREADS=5 OMP_NUM_THREADS=8
python -B ../27d-contracted-seams-20261205/prepare.py "$RUN/source.npz"
python -B ../27d-boundary-propagation-20261205/reverse.py prepare "$RUN/source.npz" "$RUN/stock.npz"
g++ -O3 -march=native -std=c++17 -fopenmp ../27d-contracted-seams-20261205/verify.cpp -o "$RUN/verify"
python -B replay.py "$RUN/source.npz" "$RUN/stock.npz" "$RUN/verify" data/mobile_*.npz data/whole_shell_9216_moved.npz
python -B split.py prepare "$RUN/source.npz" "$RUN/rays.npz"
python -B polytope.py "$RUN/rays.npz" "$RUN/rays.json" --full
```

`hinge.py`, `subphase.py`, `ambient_quotient.py`, `graft.py`, `settle.py`, and `reform.py` cover the main experiment. `repair.py` uses sparse tangent corrections at crowded interfaces. `shed.py` redistributes a heterogeneous template population. `static.py` and `mobile_fit.py` provide fixed-anchor controls and the latter permits integer transfers of points between sites. The `replay.py` verifier uses the saved rays rather than relying on any numerical trajectory.
