# 415,372 kissing directions in dimension 35

This construction increases [Philip Carder’s 415,368-point lower bound](https://doi.org/10.5281/zenodo.24707886) by **four**. Remove two antipodal pairs from the affine binary layer. In the space freed by each pair, place **two** antipodal pairs of new integer directions. Rechoose the common sign parity on 32 octad supports so the two splits work together. Keep every octad support and all of Carder’s 326 stars, 2,102 roots and 12 heads.

| Layer | Carder | This construction |
| --- | ---: | ---: |
| Affine binary directions | 131,072 | 131,068 |
| Complete signed octads | 281,856 | 281,856 |
| Stars, roots and heads | 2,440 | 2,440 |
| New directions | 0 | 8 |
| **Total** | **415,368** | **415,372** |

## Witness and proof

[The witness](witness.json) lists the four removed binary words **after** the affine shift, eight raw integer rows, and the 32 octad support masks whose parity is flipped. Normalize each direction by its own length. An octad flip changes which 128 signings are used, not how many are used. The four removed dense words are \(x, x\oplus(2^{32}-1)\) for \(x=1703755007\) and \(x=1706508112\).

The replay verifies the pinned archive from [the local Zenodo mirror](../../../research/carder/), reconstructs the binary code, and checks all changed and inherited angles. For a test vector \(u\) against an octad with entries \(\pm2\), the maximum inner product is twice the absolute sum on the support. If the maximizing signs have the wrong parity, subtract four times the smallest absolute entry on the support. The signs of a zero entry may be chosen at no cost. This checks all 128 signings simultaneously. It also checks the remaining dense directions, all sparse directions, and all new direction pairs. A positive dot product is allowed only if four times its square is at most the product of the squared norms.

The search first found rational deformations of individual dense rays, then used linear programs to find an extra ray in each resulting cavity. Binary sign changes transported the successful splits across the affine code. The final compatibility search rejected pairs of splits that require opposite parities on any shared octad. The verifier does not use a solver or floating-point arithmetic.

Run from the repository root with Python 3.10+ and NumPy.

```sh
python3 -B verifications/improved/dim35-dense-pair-splits/verify.py
```

This is a lower bound. It does not assert that 415,372 is optimal.
