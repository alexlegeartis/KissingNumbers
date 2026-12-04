# 370,590 kissing directions in dimension 33

This construction improves [Philip Carder’s 370,588-point lower bound](https://doi.org/10.5281/zenodo.24707886) by **two**. Keep his 1,837 full octad supports and all 4,380 individually listed directions. Move the unused coordinate of the affine binary layer from 32 to 30, change its affine shift, and replace one antipodal dense pair with two new pairs. Flip the common sign parity of 380 full octads, preserving 128 signings on every support.

| Layer | Carder | This construction |
| --- | ---: | ---: |
| Affine binary directions | 131,072 | 131,070 |
| Complete signed octads | 235,136 | 235,136 |
| Individually listed directions | 4,380 | 4,380 |
| New directions | 0 | 4 |
| **Total** | **370,588** | **370,590** |

## Witness and proof

[The witness](witness.json) lists the new dense coordinate order, affine shift, deleted words, integer directions, and octad parity flips. Coordinate numbers start at zero. The dense layer uses Carder’s unchanged binary generators and signs on the coordinates other than 30, in ascending order. Its affine shift is 1,118,258. The deleted words are the shift and its 32-bit complement.

The two new antipodal pairs use the deleted ray’s body signs. Their ordinary entries have magnitude 20. For the first pair, coordinate 26 reverses the deleted ray’s sign and has magnitude 40, and coordinate 30 has magnitude 65. For the second pair, coordinate 26 keeps the deleted ray’s sign and has magnitude 48, and coordinate 30 has the opposite sign to the first pair and magnitude 32. Normalize each row by its own length.

The freedom to move the spare axis matters. All of Carder’s explicit sparse directions have absolute coordinate sum at most 16, so they are compatible with any signed dense row on any 32 coordinate axes. The binary distance check is likewise unchanged by the affine shift or the relocation. This lets the split use a pair of axes that avoids the signed roots blocking it on the original spare axis.

The replay reads the pinned 33D [Carder archive](../../../research/carder/) and checks all original sparse pairs, octad support overlaps, the full affine binary layer, and every interface involving the new rows. To check a full signed octad, align its signs with the test direction and flip a smallest-magnitude entry if the prescribed parity is wrong. Positive angular products are checked by squaring and comparing exact integers. The replay uses neither a solver nor floating-point arithmetic.

Run from the repository root with Python 3.10+ and NumPy.

```sh
python3 -B verifications/improved/dim33-recentered-dense-split/verify.py
```

This is a lower bound, not an optimality claim.
