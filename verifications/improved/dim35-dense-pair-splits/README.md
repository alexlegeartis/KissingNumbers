# 415,384 kissing directions in dimension 35

Eight antipodal splits improve [Carder’s 415,368-point construction](https://doi.org/10.5281/zenodo.24707886) by sixteen points. The result is ten above [Kremer’s 415,374](https://github.com/calistra-labs/calistra-math-proofs/tree/244f0fa84ec6b13c999a5c31607353a96c8a4d41/kissing-lower-bounds) and two above [our seven-split construction](https://github.com/alexlegeartis/KissingNumbers/tree/324f0fa54fc22ce3cbe33b174ead09bfb4634bbd/verifications/improved/dim35-dense-pair-splits/).

## Construction

Kremer split seven dense pairs while keeping all 326 stars and 2,102 roots. We permute the placement of the 32 columns of Carder’s affine code, keeping coordinates 0, 3 and 18 free. This preserves the minimum Hamming distance and changes which signs the code can realize on shared octads. With this placement eight splits fit together with three re-signed head quartets and all of the original stars and roots.

| Layer | Carder | This construction |
| --- | ---: | ---: |
| Affine binary directions | 131,072 | 131,056 |
| Complete signed octads | 281,856 | 281,856 |
| Stars and roots | 2,428 | 2,428 |
| Heads | 12 | 12 |
| Split directions | 0 | 32 |
| **Total** | **415,368** | **415,384** |

Each split uses one free coordinate and one dense coordinate. In zero-based numbering the pairs are (0, 4), (0, 6), (0, 8), (0, 15), (0, 16), (0, 20), (18, 1) and (18, 6). Take a sign vector on 35 coordinates. On the chosen pair multiply its entries by 3 for the first direction and by −2 for the second. Include both antipodes. The second direction’s dense signs specify the retired affine word. Normalize each direction by its own length.

For the search, an octad containing both chosen coordinates must have parity opposite to the product of the eight signs. The two directions prescribe the same parity because both pivot signs reverse. On every other octad the largest possible dot product is at most 20 for the first direction and 18 for the second, within the respective bounds. Shared octads therefore impose linear equations over the binary field on the signs of the participating splits. For the head quartets, the pairs (0, 3), (0, 18) and (3, 18) each have two entries of absolute value 3. Reversing both of those signs and taking antipodes gives four directions with the same parity constraints. We solved the equations jointly for all three quartets and the splits. The search used syndromes of the binary code to identify which head signs were at distance at least six from every affine word. It then tested the remaining signs against the sparse layers and each other. In the successful placement, entry j of `dense_positions` gives the ambient coordinate of affine bit j.

## Exact replay

[The witness](witness.json) lists the column permutation, 16 retired dense words, all 12 retired head indices, 32 split directions, 12 replacement heads and 221 octad parity flips. The checker reads Carder’s pinned archive, reconstructs the affine code and checks each layer and all cross-layer inequalities. For every octad it maximizes the dot product over all 128 permitted signings. The proof uses integer arithmetic and does not depend on the search.

From the repository root with Python 3.10+ and NumPy, run

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verifications/improved/dim35-dense-pair-splits/verify.py
```

[The receipt](verification.json) records the verified count. The registry driver `final.py` runs the same check.
