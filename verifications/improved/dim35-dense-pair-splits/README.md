# 415,373 kissing directions in dimension 35

This construction improves the preceding [415,372-point certificate](https://github.com/alexlegeartis/KissingNumbers/tree/7b9b8000cf253fa023aab1a96fdf41bd0b2c9134/verifications/improved/dim35-dense-pair-splits/) by **1** and [Philip Carder’s 415,368-point lower bound](https://doi.org/10.5281/zenodo.24707886) by **5**.

Three dense-pair splits are chosen jointly. Relative to Carder, six old affine directions and one signed star are removed, 12 raw integer directions are inserted, and 41 octad supports retain their populations but change sign parity. The other sparse directions and every octad support are retained.

| Layer | Carder | This construction |
| --- | ---: | ---: |
| Affine binary directions | 131,072 | 131,066 |
| Complete signed octads | 281,856 | 281,856 |
| Stars, roots and heads | 2,440 | 2,439 |
| New directions | 0 | 12 |
| **Total** | **415,368** | **415,373** |

## Witness and exact replay

[witness.json](witness.json) pins the source archive and contains the actual integer directions, the removed affine words, the zero-based sparse index in the concatenation of heads, roots and stars, and the octad parity changes. Normalize each retained or new direction by its own Euclidean length. The sparse index 2154 is star index 40 in Carder’s file.

The search transported both previous split orientations to multiple pivot and spare-coordinate choices, solved the shared sign-parity restrictions, and scored compatible bundles with sparse deletions counted only once. The verification is independent of that search.

Reproduce from the repository root (Python 3.10+ and NumPy):

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verifications/improved/dim35-dense-pair-splits/verify.py
```

The checker reconstructs Carder’s pinned mirrored code, verifies the affine minimum distance and every cross-layer angle, and uses exact integer arithmetic. For all 128 signings of an octad with fixed parity, it checks the greatest possible dot product at once. New-to-new angles are checked using arbitrary-precision integer products. [Verification receipt](verification.json).

This is a lower bound, not an optimality claim.
