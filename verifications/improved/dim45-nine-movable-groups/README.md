# Three more groups in the 45-dimensional A₃ section

The construction gives **7,672,846 points**. All three groups of 1,161 new points fit. This gains **3,483** over the [previous 45D construction](../dim43-45-rebuilt-sections/) without dropping any of its positions.

| Part | Groups | Points |
|---|---|---:|
| Fixed directions | 0–4, 8, 9, 20–22 | 6,703,843 |
| Refit at squared length 60 | 5–7 | 399,816 |
| Refit at squared length 61 | 10–12 | 565,704 |
| New directions at squared length 48 | 13–15 | 3,483 |
| Total | 19 groups | **7,672,846** |

These lengths describe the anchors before normalization. The search jointly adjusts 969,003 directions. In particular it starts the length-60 groups again from their anchors. The earlier displacements are unnecessary.

## Replay

Run the following command here with Python, NumPy and a C++17 compiler supporting OpenMP and 128-bit integers. The CPU replay needs substantial time, memory and disk space. Allow at least 45 GB of free scratch space. The verifier creates its temporary directory in the current directory unless given `--work DIRECTORY`.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --workers 8
```

* `--cache DIRECTORY` reuses body enumerations. Use an empty cache or the cache of the preceding A₃ replay. Every body is checked for its norm, residue and distinctness. The number in each shell must agree with the inherited count.
* `--cuda` optionally speeds up the large central comparison with [core.cu](core.cu). This needs nvcc and a GPU supporting sm_86. Both implementations use integer products.
* `--save rays.npy` exports the certified integer rays, including the three fixed length-52 groups interspersed with the movable rows. The order is given by `ORDER[:12]` in [verify.py](verify.py). A later run with `--rays rays.npy` skips the numerical fit and rechecks every claim using the same body enumeration order.

The default run generates its own proposal. It accepts a result only after the integer checks. The recorded run checked **4,854,488,981** close pairs. This number can vary slightly with rounding in the fit because the verifier uses a displacement test to omit safe pairs within each length-61 group.

## Construction

Use the [P48m section](../dim45-p48m-partial-section/), the [calibrated shell counts](../dim44-d4-section/) and the [61 families of the earlier section](../dim43-45-rebuilt-sections/families45.json). We inherit the minimum of P48m, the congruence of its squared norms and the affine identities for the populations. The verifier recomputes the calibration (0,20,20,148). With the previous zero-based numbering the new groups consist of the following triples (class, squared body length, height).

| Group | Height −2 | Height 0 | Height 2 |
|---|---|---|---|
| 13 | (59, 44, −2) | (186, 48, 0) | (316, 44, 2) |
| 14 | (203, 44, −2) | (222, 48, 0) | (28, 44, 2) |
| 15 | (167, 44, −2) | (294, 48, 0) | (100, 44, 2) |

For a body x and height z the anchor is (x,z) in the metric diag(G,8748), where G is the rank-44 section Gram matrix. Its squared norm is 8748 R. The new groups have conflicts with groups 12, 10 and 11 respectively. Their largest original cosine is 28/√(48·61). Moving the obstructing points also affects two groups of length 60, whose largest cosine with them is already 30/√(60·61). The latter groups must accommodate all 18,954 points of length 52.

[proposal.cpp](proposal.cpp) works with displacements in the tangent spaces at the normalized anchors. It first fits the length-48 and length-52 groups together with the two larger layers. It then finds further constraints near the threshold, including interactions with the 6,656,040 central points. Two further fits use progressively smaller margins. We round the resulting coordinates in the original metric, scaling each anchor by 100,000,000. Every final ray is normalized separately.

## Why the checks suffice

For each pair of families bound the body product using the minimum squared distance of their difference class, increasing the distance by 24 if the lower shell is empty. Include the height product. Dividing by 8748 gives an integer upper bound p. The next possible value is at most p−12. The verifier checks the congruence across every pair of families of the same two groups.

Angular movements are bounded by 0.01497, 0.05605 and 0.02173 radians in the length-60, length-61 and inserted groups respectively. The verifier proves these bounds by squaring integer products against the anchors. If the combined movement is at most t, an original cosine at most 1/2 − 0.8661 t − t²/4 suffices by the triangle inequality for angles. The expression is a lower bound for cos(π/3 + t). The test covers all pairs below the peak in every group pair that requires further checks.

[integer.cpp](integer.cpp) finds the remaining peak pairs using the integral forms Gx/324 and the last coordinate 27z. For the central comparison, the verifier checks directly that any length-61 point omitted from this scan moves by at most 0.01950 radians. Within a length-61 group it suffices to check pairs where both movements can exceed 0.04440 radians. The optional GPU kernel subtracts one origin per central family and divides differences by 324. This is exact and reduces both input arrays to signed bytes. Products accumulate in signed 32-bit integers.

For every close pair the verifier compares twice the actual integer product with a lower bound on the product of the norms obtained by rounding square roots down. For fixed endpoints it takes the integer square root of the product of the squared norms. The angle estimate, pair checks and positivity of all norms together prove the count and exclude repeated directions.
