# 27D: owner-edge compensation of a 28D coordinate cut has a 202,816 ceiling

4 December 2026. **No new lower bound.** This prices a specific joint replacement mechanism, not the general kissing number or all projections. The target remains more than [Takhanov's 210,108](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1).

## Scope

Take the pinned [223,528-point 28D construction](../../verifications/improved/dim28-takhanov-root-exchange/). Choose any one of the four tail coordinates to delete. All 172,328 nonmidpoint rows are credited as if compatible (except a specific, paid equatorial deletion below). The 51,200 midpoint rows form 25,600 pairs (b, ±t) with tail length squared 32. The exact replay reconstructs the unique two deleted Leech owners u,v for every pair: their norms squared are 128, their product is 64, and b=(u+v)/2. If the deleted coordinate of t is zero, allow either, both or neither old point. Otherwise write t=(w,a) with |a|=4. Allow either projected point, or either of the two assignments of opposite edge shifts ±a(u−v)/sqrt(128) to the two remaining tails ±w. In the latter option any subset is allowed, including an independently chosen shift on a single point. Allow arbitrary deletions. The exclusions do not apply to a new carrier, additional nonmidpoint points, other shear scales, or other projection normals.

## Geometry and exact upper bound

1. For a compensated pair the edge direction is perpendicular to b. Its two norms are 128 and its pair dot is 64, exactly. Its shifted body is a convex combination of u and v, so it remains compatible with every retained equatorial root. This is the compensation mechanism, not merely a different projection axis.
2. Every affected pair can be matched to a distinct retained equatorial root y with b·y=64, simultaneously within each chosen axis. This was checked for 12,736, 12,800, 12,864 and 12,800 matched pairs respectively. An ordinary unshifted projected midpoint conflicts with its matched y, because its squared norm is 112 while its numerator product remains 64. One cannot keep both projected points. A projected midpoint and a compensated point in the *same* pair also cannot coexist: even between opposite tails their numerator product is 80. Thus an affected pair used only as a raw projection contributes at most zero new points after its distinct matched root is charged. For an upper bound we may ignore all such rows and restore their matched roots.
3. Group midpoint pairs into components of their owner graph, using the reconstructed owners as vertices. There are 6,266 four-cycles and 16 other components (536 edges in those other components). Credit both points for every one of those other edges and ignore every cross-component angle. For each four-cycle, enumerate all allowed within-component assignments of kept points, including single compensated choices, and take its exact maximum count. An unshifted point may be represented as (A+B sqrt(2))/4 with B=0; a shifted row has B=(±(u−v),0) and A four times the integer projected row. The half-dot comparison reduces to A·A' + 2B·B' + sqrt(2)(A·B' + B·A') ≤ 1024. The checker performs integer comparisons with sign taken before squaring. Within every two-affected four-cycle the optimum is four rows, not six. In a fully affected four-cycle the optimum is also four, and with zero affected it is eight.

| Deleted tail coordinate (zero-based) | Affected pairs | Four-cycle rows (upper) | Other rows credited | Upper bound including nonmidpoint rows |
|---:|---:|---:|---:|---:|
| 0 | 12,736 | 29,416 | 1,072 | **202,816** |
| 1 | 12,800 | 29,296 | 1,072 | 202,696 |
| 2 | 12,864 | 29,192 | 1,072 | 202,592 |
| 3 | 12,800 | 29,312 | 1,072 | 202,712 |

The weaker owner-incidence gate alone allows 210,820, so its apparent room is not a candidate. The loss is already forced by the local geometry of entire cycles, not a difficult global optimization or a short run that failed to find a witness.

## Reproduce

Copy [the input witness](../../verifications/improved/dim28-takhanov-root-exchange/data/coordinates28_223528.npz) into a scratch directory as `d28.npz` and copy `verify.py` there. Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 verify.py` (NumPy and SciPy). It authenticates the SHA-256, reconstructs the 196,560 Leech roots, independently verifies every chosen matching edge and equality using integer multiplication, and enumerates the local assignments. Binary32 is used only for the screening integer dot matrices; each 24-term absolute sum is far below 2^24, so their equality tests are exact. No new witness or record table changes.
