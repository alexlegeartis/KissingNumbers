# 49D: exact blocker census for norm-8 sums of two incumbent owners

The pinned [49D construction](https://github.com/alexlegeartis/KissingNumbers/tree/44a2946b6f09a76ee47316f40590e82e2ba3247c/verifications/improved/dim49-joint-signed-exchange) has 52,431,658 points and 15,656 owner directions of squared norm 6. For two such directions (x,z) with inner product −2, the vector (y=x+z) has squared norm 8. Lift it to both latitudes (t=\pm 1/2), scaling the normalized body by (\sqrt{3}/2). The minimum squared norm 6 of the source lattice bounds the dot product of a norm-6 equatorial direction and (y) by 4; no equatorial direction must be cut. However an incumbent latitude owner (q) conflicts exactly when (q\cdot y\ge 3).

The full census covers **4,092,986** unordered owner pairs. A norm-8 donor of this type conflicts with at least **31** distinct old owners: its two parents plus at least 29 external blockers. Each removed owner costs one net point after restoring its equatorial point. Consequently no collection of up to 15 such donors can give a positive exchange, even if all blockers overlap. This rules out the proposed three-donor triangle, not exchanges with at least 16 donors, other norm-8 directions, or other carriers. No record table has changed.

Run from the checkout with NumPy:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python research/dim49-owner-sum-census/check.py
```

Both source files are SHA-256 checked. In the pinned Gram representation all dot products are integral. The checker bounds the absolute sum of products by (2^{53}) before using binary64 matrix multiplication; it also verifies diagonal norms and the incumbent off-diagonal bound of 2. The blocker predicate for nonparents then reduces to `(dot(q,x) >= 2 and dot(q,z) >= 1) or vice versa`. Packed bitsets count it exactly. Pairs exceeding 48 external blockers are dropped only after a monotonically increasing partial count passes 48. All lower counts are cross-checked against direct integer sums.
