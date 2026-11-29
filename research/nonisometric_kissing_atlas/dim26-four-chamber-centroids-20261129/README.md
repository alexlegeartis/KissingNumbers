# At least 1,025 non-isometric 26D configurations with 201,212 contacts

**Counts.** Exactly 1,024 constructions in the explicit ten-bit family below are pairwise non-isometric. They are also all distinct from the original 201,212-point construction, giving at least 1,025 classes including that original. This matches, and does not improve, the external benchmark. It does not establish the 26D kissing number or classify all codes at this size. The underlying exterior, frame, and 26-row template are due to **Rustem Takhanov**, [v0.2, pinned source](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates). This project entry (2026-11-29) contributes the independent chamber reorientations and the exact inequivalence count; cite the first commit adding the folder using [project citation guidance](../../../CITATION.cff).

## Why independently reorienting the chambers preserves every constraint

Normalize all points to length one. Takhanov’s published exterior has 200,864 points off a ten-dimensional subspace. Within that subspace, use the published orthonormal frame, with four five-coordinate chambers A=(0,1,2,3,9), B=(0,3,5,7,8), C=(1,2,4,6,8), D=(4,5,6,7,9). There are 20 signed coordinate axes, 224 full signed tetrad directions, and 26 unit template points in each chamber. The replay checks that these layers are exactly those of the original certificate, reconstructs the Leech shell and compact literal exterior, and checks that the latter sums to zero. Exterior pairs themselves lie in the verified [original witness](https://github.com/k-nic/KissingNumbers/blob/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/reports/verify_d26.json).

Each of the 26 template vectors has coordinates of magnitude at most 1/2, and its pairs have dot at most 1/2. A signed coordinate permutation within the same chamber preserves those facts. A pair of chambers shares at most two frame coordinates, hence their mutual dots are at most 2·(1/2)^2=1/2, regardless of the two reorientations. A tetrad uses at most two coordinates of any chamber and has magnitudes 1/2, so the same bound applies to those comparisons; the axes follow from the coordinate caps. For an exterior point, let p be four times its projection in the normalized ten-coordinate frame. The 2,601 distinct p are integral and their ℓ1 norm on any of the four chamber supports is at most 4 by exact replay. Their actual dot with any chamber row is thus at most (4/2)/4=1/2. This proves all comparisons for all independent signed coordinate permutations, using a single exterior reconstruction rather than testing the 1,024 applications individually. Since two equal unit vectors would have dot 1, the comparisons also prove that the total remains 200,864+244+4·26=201,212 distinct rays.

## Ten bits with distinct centroid norms

In each chamber replace template coordinate order 0,1,2,3,4 by the indicated template coordinate indices:

| Chamber | New order |
| --- | --- |
| A | 4,3,0,2,1 |
| B | 2,0,1,3,4 |
| C | 2,0,1,3,4 |
| D | 4,2,3,1,0 |

Each of the ten frame coordinates occurs in exactly two chambers. Bit i independently flips coordinate i in the first of those chambers (in the order A,B,C,D), leaving its other chamber alone. The exterior, axes, and tetrads all sum to zero exactly, so sum the remaining 104 rays to get the whole code's vector sum. Write S_j for the signed sum of coordinate j in the unpermuted template. Their common denominator is Q=21,138,840,473,115,865,500. For each two-owner coordinate i, its contribution to the squared norm of the total sum is (±S_a+S_b)^2, with a,b from the table. Hence every bit choice has an exactly computed integer numerator over Q². Enumerating only 1,024 sign choices gives **1,024 distinct numerators**; the original Takhanov numerator 124092682375128836440650631064448189000 is absent. The norm of the vector sum, equivalently the norm of the centroid at fixed count, is an orthogonal-isometry invariant. This also distinguishes the sets under arbitrary ambient Euclidean isometries, since for N unit vectors that squared norm equals N² minus the sum of all unordered squared pair distances.

## Witness and replay

Supply the original [d26_blocks.json and d26_certificate.npz](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data); both SHA-256 values are checked before reading. From this directory run:

~~~sh
node verify.cjs /path/to/Takhanov/version2/certificates/data
node verify.cjs /path/to/Takhanov/version2/certificates/data 0
~~~

The first command verifies the exact count; the second additionally emits the 104 ambient coordinate rows to substitute for the original rational part of Takhanov’s compact witness. A mask from 0 to 1023 selects any member. Each emitted row is 26 integer numerators followed by one positive denominator, in the source's squared-norm-128 normalization. Divide by one further factor √128 for unit vectors. All other points are unmodified, so the base may be reconstructed with the original source replay. The geometric inequivalence proof uses no floating-point tolerance.
