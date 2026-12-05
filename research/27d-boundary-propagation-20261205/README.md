# Rebuilding the 27D carrier around eight-dimensional anchors

5 December 2026. **No new 27D lower bound.** The comparison remains the independently checkable 210,108-point coordinate construction in [Takhanov's version 0.1 archive](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version1/certificates). This study explores a different carrier. The certificates below do not assume that Takhanov's lifted points, heads, row midpoints, or surviving native sites must coexist with the new points.

## Reverse the carrier

Use the octad coordinates as an 8D anchor space and its orthogonal complement together with all three tails as a 19D residual space. The 69,120 original native Leech roots organize into 2,160 anchor sites of 32 points. Each site has projection of squared length 64 in the convention where the total squared norm is 128. Its sixteen antipodal residual lines form an orthogonal frame. The floor is built separately from these 69,120 points.

At the original anchor radius, subtracting the common anchor leaves a residual code with nonpositive mutual products in 19 dimensions, so there are at most 38 points per site. The bound follows from `tr(G²) ≤ 2N` and the rank bound `tr(G²) ≥ N²/19` for the normalized residual Gram matrix. Even putting 38 rows at all 2,160 sites, with the larger fixed floor of 127,452 points, gives only **209,532**. This scoped bound does not apply when the radii move, when anchors move, or when there are added layers outside the stated floor and sites.

With separate contracted radii, the situation is different. For two lifts at scaled anchor directions of correlation `q`, with unit-scale anchor radii `t_i,t_j`, the residual correlation budget is `(1/2 - q t_i t_j)/sqrt((1-t_i²)(1-t_j²))`. At an anchor edge with original product 48 (`q=3/4`), a common contraction from squared radius `1/2` to `3/8` raises the cross-residual budget from `1/4` to `7/20`. This is a joint problem, not an instruction to maximize the radius reduction independently at each site.

The 2,160 anchors form 135 classes of 16 sites with a common residual frame. Inside a class the anchor directions are eight antipodal pairs. Between classes the maximum anchor product is 32 or 48. The product-48 quotient has degree 64. Its adjacent pairs have 28 common neighbours and other distinct pairs have 32. The exact weak-clique census gives 270 cliques maximal by inclusion, all of size 15, with a cover by nine disjoint cliques. [Quotient and cover](data/quotient.npz).

For two eight-support anchors with their magnitude-six entries in different coordinates, their product can be 48 only if all eight signs agree. Thus two such anchor orbits with different octad sign cosets have no product-48 contacts. More generally the full relative-sign test gives ten unused eight-support orbits with no product-48 contacts to any of the three solved templates. The `--weak-later` expansion prioritizes these orbits while still checking the lower-product interfaces.

## Exact constructive tests

Each array stores integer directions. A positive dot `a·b` is admissible exactly when `4(a·b)² ≤ (a·a)(b·b)`. Fixed rows are Leech shell subsets and twelve poles. The three floors used here have 127,452 points (heavy Leech rows, both pure layer sets, poles), 123,132 (exclude pure Barnes–Wall), and 122,892 (exclude both pure sets).

| Module | Moving sites and rows | Fixed floor | Verified pairs involving new rows |
| --- | ---: | ---: | ---: |
| [Three jointly optimized Golay templates](data/joint_golay_96x42.npz) | 96 × 42 = 4,032 | 123,132 | 504,594,720 |
| [Two jointly optimized Golay templates](data/joint_golay_64x42.npz) | 64 × 42 = 2,688 | 123,132 | 334,590,144 |
| [Joint eight-support and four-support templates](data/mixed_golay_48_sites.npz) | 32 × 44 + 16 × 38 = 2,016 | 123,132 | 250,265,232 |
| [Higher-density Golay template](data/golay_32x48.npz) | 32 × 48 = 1,536 | 123,132 | 190,309,632 |
| [Two complete interacting frame classes](data/two_frame_classes_32x42.npz) | 32 × 42 = 1,344 | 127,452 | 172,197,984 |
| [One complete frame class](data/one_frame_class_16x44.npz) | 16 × 44 = 704 | 127,452 | 89,973,664 |
| [Six-site strong seam](data/strong_seam_6x48.npz) | 6 × 48 = 288 | 127,452 | 36,747,504 |
| [Golay-generated module](data/golay_32x44.npz) | 32 × 44 = 1,408 | 123,132 | 174,360,384 |
| [Four-support anchors with an order-2 stabilizer](data/four_support_16x38.npz) | 16 × 38 = 608 | 123,132 | 75,048,784 |
| [Four-support anchors with an order-4 stabilizer](data/four_support_8x40.npz) | 8 × 40 = 320 | 123,132 | 39,453,280 |
| [Moved anchors at 32 sites](data/moved_axes_32x42.npz) | 32 × 42 = 1,344 | 122,892 | 166,069,344 |
| [Moved anchors, neither pure layer fixed](data/moved_axes_8x52.npz) | 8 × 52 = 416 | 122,892 | 51,209,392 |

The 1,408-point Golay module is generated from **one** 44-point template. Five independent recovered Golay sign changes have independent restrictions to the octad and act on three tail signs via freely chosen binary characters. Every pair of orbit images is checked by transferring one point to the template and taking the relative sign change of the second, followed by an independent integer-direction replay. The 2,688- and 4,032-point constructions each jointly optimize all relative sign changes of separate 42-point templates under one common group. The 4,032-point module was obtained by restarting from the closest three-template fit and weighting the largest violations more heavily. Its full replay checked all **8,085,277,866** pairs in the 127,164-point partial packing. The two four-support modules reach counts that the tested fits with paired antipodal residuals did not. The 2,016-point mixed module also checks an actual interface between the eight-support and four-support types. In the moved-anchor modules both pure Leech layers are absent and the anchor directions themselves are free variables.

Four-template fits at 5,376 points did not pass. The lowest observed peak was about 0.5020254 after releasing residual antipodality. Choosing only weakly interacting fourth orbits did not remove the remaining violations in the tested runs. These are numerical outcomes, not upper bounds.

For orientation, with the 123,132-point floor the rebuild needs 86,977 added points. The explicitly checked phase used for `golay_32x44.npz` splits the eight-support anchors into 32 orbits of size 32. The four-support anchors fall into 47 orbits of size 16, 44 of size 8, and four of size 4. Taking 44, 38 and 40 points per site on the first three classes of orbits gives a concrete **210,844-point schedule**, leaving the four smallest four-support orbits and all axis anchors empty. Raising 44 to the isolated tested value 48 would give **214,940**. Each of the listed per-site densities is attained in an exact module on some tested orbit. Extending them to the entire inventory under a common phase and satisfying the cross-template inequalities is **not** established. The released incumbent is not used as stock to fill any holes in the budget.

## What failed when preserving the incumbent

The full-packing boundary waves used both the original and a previous exact 96-head alternate. They moved literal obstructing heads and opened real neighbouring fibres, rather than only redesigning a detached seam. None of the 72 trials at nominal size 210,109 passed. Tangent polishing of the best original starts reduced the worst product to about 0.52481, against a required maximum of 0.5. Charging the union of rounded wave rows back to each stock found an exact distinct blocker for each of the eleven retained rays with price at most sixteen. This tests that finite harvest only. The new 1,408-point Golay module separately requires 39,658 deletions when priced as a literal splice into the original packing. It was designed for a new floor, not as a trade with the old outer layers.

The contracted-chord pass allowed bodies strictly inside each of the 2,966,566 chords between the pinned absent endpoints, with 336 opposite-tail lines. Exactly 570,406 bodies admitted a line against the fixed heads and poles. The least signed-ray price in this deck was 27 incumbent midpoint rows. Opposite choices have the same individual price. The 8,736 signed rays with price up to 29 have 8,736 distinct incompatible incumbent midpoint rows, verified by individual signed integer comparisons. This is a no-gain certificate for that sub-bank, not an exclusion of other contractions or simultaneous redesign.

## Reproduction

Run in this directory using the affinity policy in [AGENTS.md](../../AGENTS.md), with `RUN` a fresh scratch directory. The reused prepare step reconstructs the pinned shell from the repository archive. The verifier is independent of the optimizers. The optional `--full` flag also replays all fixed–fixed comparisons.

```sh
export OPENBLAS_NUM_THREADS=5 OMP_NUM_THREADS=8
python -B ../27d-contracted-seams-20261205/prepare.py "$RUN/source.npz"
python -B reverse.py prepare "$RUN/source.npz" "$RUN/stock.npz"
g++ -O3 -march=native -std=c++17 -fopenmp ../27d-contracted-seams-20261205/verify.cpp -o "$RUN/verify"
python -B certify.py witness "$RUN/stock.npz" "$RUN/verify" "$RUN/checked" data/*x*.npz data/mixed_golay_48_sites.npz
python -B quotient.py "$RUN/stock.npz" "$RUN/quotient.npz" --phase data/golay_32x44.npz
```

`reverse.py` fits the new fixed-direction carriers. `rebuild.py` moves the anchors and can discard both pure sets. `orbit.py` fits one signed group template with a linear-program check for the same-ray orbit distances. `multi_orbit.py` joins independent templates with a shared sign subgroup. It accepts `data/joint_golay_96x42.npz` as a direct, tested warm start for a fourth template. `join_polish.py` uses a tangent minimax objective on the quotient. `propagate.py`, `wave_lp.py`, `polar.py`, `saturation.py`, and `contracted_chords.py` are experiments at retaining the full incumbent. Numerical failures are not geometric upper bounds.
