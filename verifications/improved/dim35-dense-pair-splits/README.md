# 415,382 kissing directions in dimension 35

Seven antipodal splits improve [Carder’s 415,368-point construction](https://doi.org/10.5281/zenodo.24707886) by fourteen points. The result is eight above [Kremer’s 415,374](https://github.com/calistra-labs/calistra-math-proofs/tree/244f0fa84ec6b13c999a5c31607353a96c8a4d41/kissing-lower-bounds) and nine above [our previous three splits](https://github.com/alexlegeartis/KissingNumbers/tree/f0399e5dcf6b1312f34c24b8c839ecc51d0dfe1b/verifications/improved/dim35-dense-pair-splits/).

## Construction

Kremer showed how to keep all 326 stars and 2,102 roots while splitting seven dense pairs. Here all seven splits use partners of squared norms 51 and 41. We change the signs on all three original head quartets. The new quartets fit together with the seven splits and the complete sparse layers. This gives twelve heads, eight more than Kremer’s single quartet.

| Layer | Carder | This construction |
| --- | ---: | ---: |
| Affine binary directions | 131,072 | 131,058 |
| Complete signed octads | 281,856 | 281,856 |
| Stars and roots | 2,428 | 2,428 |
| Heads | 12 | 12 |
| Split directions | 0 | 28 |
| **Total** | **415,368** | **415,382** |

Each split uses one free coordinate and one dense coordinate. In zero-based numbering the pairs are (0, 6), (0, 16), (0, 26), (0, 32), (0, 33), (18, 1) and (18, 31). Take a sign vector on 35 coordinates. On the chosen pair multiply its entries by 3 for the first direction and by −2 for the second. Include both antipodes. The second direction’s dense signs specify the retired affine word. Normalize each direction by its own length.

For the search, an octad containing both chosen coordinates must have parity opposite to the product of the eight signs. The two directions prescribe the same parity because both pivot signs reverse. On every other octad the largest possible dot product is at most 20 for the first direction and 18 for the second, within the respective bounds. Shared octads therefore impose linear equations over the binary field on the signs of the participating splits. For the head quartets, the pairs (0, 3), (0, 18) and (3, 18) each have two entries of absolute value 3. Reversing both of those signs and taking antipodes gives four directions with the same parity constraints. We solved the equations for these quartets and the splits jointly, then tested the signs against the affine code, the sparse layers and each other.

## Exact replay

[The witness](witness.json) lists the 14 retired dense words, all 12 retired head indices, 28 split directions, 12 replacement heads and 230 octad parity flips. The checker reads Carder’s pinned archive, reconstructs the affine code and checks each layer and all cross-layer inequalities. For every octad it maximizes the dot product over all 128 permitted signings. The proof uses integer arithmetic and does not depend on the search.

From the repository root with Python 3.10+ and NumPy, run

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verifications/improved/dim35-dense-pair-splits/verify.py
```

[The receipt](verification.json) records the verified count. The registry driver `final.py` runs the same check.
