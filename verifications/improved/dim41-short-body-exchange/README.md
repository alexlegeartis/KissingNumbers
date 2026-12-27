# More short bodies in the 41-dimensional projection

The [earlier projection](../dim41-45-coupled-exchanges/#41d--two-polar-simplices) provides 1,460,064 points before the polar exchange. Removing 114 and inserting 153 gives **1,460,103**, a gain of **27** over the previous 1,460,076.

The search started with the two sets of six polar directions and their 42 adjusted neighbors. We examined additional squared-radius-12 bodies at both signs of the height coordinate. We prioritized bodies obstructed by very few squared-radius-14 directions. For 27 successful candidates we moved 72 such neighbors, then fitted the resulting set together with the polar exchange. The final coordinates are integer rays in the original metric.

## Exact replay

Run this command in this directory with NumPy and a C++17 compiler.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --workers 8
```

An optional `--cache DIR` reuses shell enumerations. Use a fresh directory or the 41D cache from the earlier coupled exchange. The [verifier](verify.py) checks the hash of the [42D section](../dim41-43-affine-sections/configuration_42.npz) and calls the [projection verifier](../dim41-45-coupled-exchanges/verify.py). It inherits the parent section's family counts and angle inequalities. It checks the integer cutoff transfer for 150 families and also includes the 495 recentered bodies of family 38 in the direct checks.

Start from the projection before its polar exchange. In [delta41.npz](delta41.npz), delete the bodies in `remove` from the corresponding zero-based `groups`. Normalize each row of `rays` in the metric diag(G,6), where G is the parent body Gram matrix. All comparisons involving insertions use integer arithmetic. For positive scalar products the square of twice the product must be at most the product of the squared norms. This check also excludes repeated directions.
