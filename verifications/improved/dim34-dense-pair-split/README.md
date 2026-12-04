# 391,010 kissing directions in dimension 34

This construction improves [Philip Carder’s 391,008-point lower bound](https://doi.org/10.5281/zenodo.24619144) by **two**. Replace one antipodal pair in Carder’s affine binary layer with two new antipodal pairs. Flip the common sign parity on 220 octads. Every octad support, star, root and rational head remains.

| Layer | Carder | This construction |
| --- | ---: | ---: |
| Affine binary directions | 131,072 | 131,070 |
| Complete signed octads | 257,664 | 257,664 |
| Stars, roots and heads | 2,272 | 2,272 |
| New directions | 0 | 4 |
| **Total** | **391,008** | **391,010** |

## Witness and proof

[The witness](witness.json) lists the two removed binary words **after** the affine shift, four integer coordinate rows, and the 220 octad supports whose parity changes. Each changed octad still has all 128 signings of the specified parity. Normalize each direction by its own length.

The replay reads Carder’s nested archive from [the local Zenodo mirror](../../../research/carder/) and checks the inner witness hash. It reconstructs the binary code, verifies the support overlaps, and checks all inherited and changed interfaces. To find the maximum dot product against a full signed octad, align its signs with the test vector, then flip a smallest-magnitude entry if the parity is wrong. Dot products are compared to the angular threshold using integer squared norms. The replay uses neither a solver nor floating-point arithmetic.

The search first found a rational displacement of a dense pair that retained the other layers, then found a second direction in the freed region. Choosing octad parities based on the proposed new ray, as well as respecting the original heads, was what made the split possible. The four raw integer rows were certified after rounding and all four original heads are retained.

Run from the repository root with Python 3.10+ and NumPy.

```sh
python3 -B verifications/improved/dim34-dense-pair-split/verify.py
```

This is a lower bound, not an optimality claim.
