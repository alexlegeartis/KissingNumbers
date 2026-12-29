# Joint exchanges in two P48q sections

| Dimension | Starting section | Removed | Inserted | New lower bound | Gain over the reference bound |
|---:|---:|---:|---:|---:|---:|
| 41 | 1,460,064 | 2,923 | 3,031 | **1,460,172** | +69 |
| 42 | 1,991,475 | 21,009 | 22,311 | **1,992,777** | +1,302 |

## How to reconstruct the points

Start with the [42D affine section](../dim41-43-affine-sections/configuration_42.npz). Its 184 families use a rank-40 body metric G. A body x has residue c modulo 3 and xᵀGx = 3r, where r is its squared length in the body metric G/3. Write the eight head coordinates as (a,a,b,−b,a,a,a,−a). The corresponding ray is (24x,a,b) in the metric diag(G,18,6). Keep the six pure heads, with zero body.

For 41D use the [projection](../dim41-45-coupled-exchanges/verify.py) before its polar exchange. Keep the 150 selected families, using rays (24x,b) in the metric diag(G,6). Also include the 495 bodies of family 38 with zero head. This gives 1,460,064 points. The [reference bound](../dim41-short-body-exchange/) had 1,460,103 points.

In [delta41.npz](delta41.npz) and [delta42.npz](delta42.npz) each row of `remove` specifies a body x in the corresponding zero-based family in `groups`. Delete these points and insert the rows of `rays` in the same metric. Normalize each direction separately. The [counts](claims.json) include the retained pure heads in 42D.

## Search

The [earlier 41D fit](https://github.com/alexlegeartis/KissingNumbers/tree/5ed2f0f85867aaf47ecc3217db86ed385e8af351/verifications/improved/dim41-42-neighbor-exchanges) gained 96 points over the projection and reached 1,460,160. The new fit adds 12 more. We revisited rejected directions and expanded each set of movable neighbors. For the first six directions we also allowed larger shells to move temporarily, then restored them and fitted the shorter layers again. For the other six, we fitted the short layers directly. Combining the twelve separate fits produced nine conflicting pairs. A joint adjustment of the 3,031 rays resolved them.

The final 41D exchange removes 2,598 directions at r = 14, 320 at r = 12 and five at r = 10. All families with r ≥ 16 stay fixed. Inserting 3,031 directions gives 108 more points than the projection and 69 more than the 1,460,103 reference bound in the table.

In 42D we tested 3,642 short bodies at r = 12 using three initial head directions separated by 120 degrees. Each candidate initially conflicted with 8 to 28 points at r = 14. There were 66,900 conflicts with 46,278 distinct neighbors. We first fitted a candidate and its neighbors individually, then built a graph recording shared neighbors and new conflicts between fits. We fitted groups of up to seven candidates together. A final joint adjustment resolved 105 conflicts between the resulting groups.

## Exact verification

Run the following command here with NumPy and a C++17 compiler supporting OpenMP and 128-bit integers.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --workers 8
```

Supply `41` or `42` before the options for just one dimension. The optional `--cache DIR` reuses body enumerations. Both dimensions can share a fresh cache or the 41D cache from the coupled exchange.

The [verifier](verify.py) pins the data for the [parent proof](../dim41-43-affine-sections/). It inherits the family populations and angle bounds for unchanged pairs. It checks the cutoff transfer to the 150 projected families and includes the recentered points and the pure heads in the direct checks. Every enumerated body is checked for its norm, residue and distinctness. Every requested deletion must occur exactly once.

For squared norms u and v, twice the product must be at most √(uv). For pairs involving an inserted ray within the explicit lists, [check.cpp](check.cpp) uses the lower bound ⌊10000√u⌋ ⌊10000√v⌋ / 10⁸. For a comparison with an unchanged family, write the product as 24 fᵀx + h where f is the body part of the linear form and h is the head contribution. The integer threshold on fᵀx is ⌊(⌊√(uv)⌋ − 2h) / 48⌋. We first replace f by s⌊f/s⌋ and allow an error of 40s max |xᵢ|. Every inconclusive comparison uses the full integer form. This proves the angular bound and rules out duplicate directions.

For large families on AVX2 builds, the checker transposes tiles of 256 bodies by coordinate pairs. Each 32-bit lane accumulates the same 40-term coarse product as the portable loop. The verifier bounds its absolute term sum by 40 × 20,000 × max |xᵢ| < 2³¹. The checker uses the portable loop if a coarse threshold does not fit a signed 32-bit integer. Both paths test every inconclusive pair with the full 64-bit form.
