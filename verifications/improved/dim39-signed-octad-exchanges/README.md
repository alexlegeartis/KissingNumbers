# 841,748 kissing points in dimension 39

This construction gains **768 points** over [S. Ma’s 840,980](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing#dimensions-covered-by-cohn)
in the [26 December 2026 table](../../../upper_bounds/cohn_20261226.json).
Run `python verify.py` with Python 3.10+ and the standard library. The checker
reads only [d39.json](d39.json) and [claims.json](claims.json).

| Family | Ma | Here | Change in points |
|---|---:|---:|---:|
| Dense | 393,216 | 393,216 | 0 |
| Full octads | 3,142 × 128 | 3,121 × 128 | −2,688 |
| Half octads | 666 × 64 | 720 × 64 | +3,456 |
| Roots | 2,964 | 2,964 | 0 |
| **Total** | **840,980** | **841,748** | **+768** |

## Exchange

The [fixed-support bound](../../../research/signed-support-barriers-20261225/#39d-with-unrestricted-residual-signs)
caps the sparse layer if all 3,142 full octads are retained. The new
configuration drops 43 full supports and adds 22. It also removes 18 half
supports and introduces 72. Sign choices on surviving half supports can change.

Group axes into consecutive blocks of lengths 8, 8, 8, 8 and 7. Use labels
0 through 7 in each block, with label 7 absent in the final block. The
search released the 64 full supports with block sizes 4, 2, 2, 0, 0 in some
order and a two-element block containing label 7. It also released the
144 half supports of type 2, 2, 2, 2, 0 missing the last block and the 18
of type 3, 2, 1, 1, 1. The selected full and half support sets are each
invariant under the simultaneous permutation (0 2 3)(1 6 5).

For each candidate the choices were empty, half or full. Each five-set
can occur in at most one full or two half supports. For a half support,
assign one of the three nonzero binary columns of length two to each
axis. The resulting two parity equations must have rank two. When two
such supports share five or six axes, impose opposite parities on one
common check. The search used integer optimization with these conditions
and the order-three symmetry. The certificate gives a feasible assignment.
No optimality assumption enters the count.

## Exact geometry

Bit zero is axis zero. Normalize the following two layers separately.

* **Dense layer.** Each entry in `dense` is an offset mask and three tail
  coordinates. XOR the offset with each combination of `generators` and
  put −6 at set bits and +6 elsewhere on the first 36 axes. Append the
  specified tail. Squared norm is 1,440. The verifier checks the 16
  generators are independent and every nonzero combination has weight at
  least ten. Between any two banks with tails *a* and *b*, the maximum
  product is 36(36 − 2*h*) + *a*·*b*, where *h* is the minimum weight in
  the translated difference code. It is at most 720.
* **Sparse layer.** Every octad has eight entries ±1, hence squared norm
  eight. For each `full` mask take every even signing. For each
  `half` row `[h, p, a, q, b]`, use support *h* and every negative mask
  whose overlap parities with *p* and *q* are *a* and *b*. Two independent
  checks covering the support give 64 signings and exclude a single sign
  change. Full supports share at most four axes with every different
  support. For each pair of half supports with larger overlap the checker
  finds a common parity check with opposite values among the two checks
  and their XOR. At least one sign differs, so the product is at most
  6 − 2 = 4. Add all four roots with entries ±2 on each pair of axes.
  Their product with every other sparse point is at most four.
* **Mixed products.** The eight largest dense magnitudes sum to 52, and
  a root can contribute at most 32. Both satisfy the required bound
  since 4 × 52² ≤ 1,440 × 8.

## Sources

The input was [Ma’s d39.npz](https://github.com/seanmamasde/llmcosolver/blob/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses/d39.npz),
SHA-256 `dde6225f6414b758be054e611c056fae8d445c33103422fc7f53800aa48a29d8`.
The affine banks encode the [earlier orthoplex construction](../dim39-binary-orthoplex-cosets-834460/)
at three times its original dense scale. Its binary code comes from
[Grassl’s tables](https://www.codetables.de/BKLC/BKLC.php?q=2&n=36&k=16).
The signed sparse layer adapts Ma’s supports as described above. See
[Ma’s source notes](https://github.com/seanmamasde/llmcosolver/blob/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses/SOURCES.md),
[Qihong Lin](https://github.com/QH-Lin/kissing-numbers-33-39/tree/0c4e2bd486061b3fd55e128ac3497bfb12b73f07),
[P. Carder](https://doi.org/10.5281/zenodo.25144720), the [Ma notice](Ma-LICENSE.txt)
and the [Lin notice](Lin33-LICENSE.txt) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
