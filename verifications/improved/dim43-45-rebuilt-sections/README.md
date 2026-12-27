# A change of section in dimensions 43 and 45

| Dimension | Previous repository result | New lower bound | Gain |
|---|---:|---:|---:|
| 43 | [2,921,672](../dim43-45-wider-exchanges/) | **2,943,213** | **21,541** |
| 45 | [7,668,879](../dim45-three-new-shells/) | **7,669,363** | **484** |

Run the two replays here with Python, NumPy and a C++17 compiler. The second uses OpenMP and signed 128-bit integers. Run with assertions enabled.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify43.py --workers 8
OPENBLAS_NUM_THREADS=1 python3 -B verify45.py --workers 8
```

The 45D replay accepts `--cache DIRECTORY` for repeated enumeration and `--save DIRECTORY` to export the fifteen arrays of adjusted integer rays. Use a fresh cache or one dedicated to this replay.

## 43D

We regrouped the P48p construction using six simple roots of E₈ with diagram E₆. This leaves 42 body coordinates and one scalar height. The large families of the search had squared lengths 54, 50, 44 and 42 in the 42-dimensional body. With the central height zero and the two height extremes for length 50 fixed at ±2, the search admitted twelve families of length 44 and three of length 42. A useful choice puts the former near heights ±1.37575 and ±0.36345, and the latter near 0.8166. For the smaller families we split the 42-dimensional sections into 40-dimensional residue classes again, varied the E₈ orientation and selected compatible triples of head coordinates.

The two coordinates from the E₆ complement have Gram matrix `[[2,-3],[-3,6]]`. Together with the scalar height they can be expressed in rational coordinates in the original head convention. The triple (b,c,h) gives (b+h, b−3c+h, −2b+3c+h)/3. The final triples include independent adjustments. The largest gain is in the length-12 layer, with 103 complete families in place of 61. All 438 families now have a common head within each family.

| Body squared length r | Families | Points |
|---:|---:|---:|
| 18 | 1 | 1,084,590 |
| 16 | 12 | 1,389,900 |
| 14 | 45 | 413,100 |
| 12 | 103 | 50,985 |
| 10 | 277 | 4,638 |

[heads43.npz](heads43.npz) is a direct specification independent of the search. Use the supplied rank-40 positive definite Gram matrix G divided by three for the body and the ordinary Euclidean product on three extra coordinates. Each row specifies **all** integer x with x ≡ c mod 3 and xGxᵀ = 3r, paired with the head z/D for D = 300,000,000. Normalize each resulting vector separately.

[verify43.py](verify43.py) checks the Gram matrix against the [P48p archive](../dim41-43-affine-sections/), checks the head rank and calls the affine integer enumerator in full recount mode. For rows (r,z) and (s,w), write N = rD² + z·z and M = sD² + w·w. The angle condition requires

    2xGyᵀ ≤ floor((floor(sqrt(9NM)) − 6z·w) / D²).

Subtract the cutoff from 3(r+s) to get the required lower bound on the squared difference in G. The body residues are in the kernel of G modulo three. Evenness then fixes each difference length modulo 18. The verifier excludes every shorter positive length by integer enumeration and checks coincident bodies separately when two rows use the same residue and length. It counts every body shell, sharing enumerations up to sign, without using the projected population estimates.

## 45D

Here the search uses three normals of type A₃ in the [P48m section](../dim45-p48m-partial-section/). Removing the fourth normal restores one scalar coordinate. Each of the 16 groups below splits into ordinary D₄ classes at integer heights. This lets us reuse the proved [D₄ counting identities](../dim44-d4-section/) and work in the existing coordinate basis.

| A₃ group numbers | Squared length before adjustments | Points per group |
|---|---:|---:|
| 0 | 72 | 6,656,040 |
| 1 | 48 | 1,161 |
| 2–4 | 53 | 9,072 |
| 5–7 | 60 | 133,272 |
| 8 | 45 | 256 |
| 9 | 45 | 216 |
| 10–12 | 61 | 188,568 |
| 20–22 | 52 | 6,318 |

The last three groups would each conflict with one of groups 5–7. The worst cosine before movement is 28/√(52·60), about 0.50128. We keep all three new groups and move every direction of groups 5–7 individually. This gives 7,269,547 fixed points and 399,816 adjusted points.

Each [family row](families45.json) records the zero-based D₄ class index, body squared length r, height numerator and A₃ group number. Let z be the numerator divided by 10⁶. In the 44-coordinate kernel basis B of the P48m archive, the metric is BGBᵀ/8748. Append height z and normalize. For the fifteen families numbered 20 through 34, replace these anchors by the integer proposals in the same metric before normalization. The proposals use the [tangent projection routine](../dim45-three-new-shells/contacts.cpp). All acceptance tests use integers.

[verify45.py](verify45.py) inherits the parent minimum six, the complete two-normal slice and the affine population formulas. It recomputes the calibrations (0,20,20,148), checks the D₄ residues and recovers the A₃ labels. In label units of 1/324 the last coordinate is 54z modulo 324. Subtracting 54z times (1,1/2,1/2) from the first three entries gives the projected label. Each group has a common projected label and a common r + z². The replay enumerates and checks the 36 D₄ shells needed for individual tests, including their full counts and distinct coordinates.

For distinct bodies use the inherited squared difference bound d, increased by 24 when the first shell is empty. The next possible squared difference increases by another 24. Thus an anchor product before normalization is at most (r+s−d)/2 + zt for heights z,t. For two fixed points check the normalized bound against 1/2. For every replacement verify a chord length at most 0.013 from its unit anchor by squaring the positive inner-product inequality. Moving one unit vector changes its product with any fixed unit vector by at most 0.013 by Cauchy–Schwarz. With two movements the change is at most 0.026. Every pair of movable anchors has cosine at most 0.474. For one movable anchor the bound 0.487 suffices. Where this fails, check the bound again at d+24 and test every distance-d contact directly. The replay checks 213,316,490 such products using integer square roots and conservative rounding.

Both conclusions are constructive lower bounds.
