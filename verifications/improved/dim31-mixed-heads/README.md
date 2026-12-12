# A 251,600-point kissing configuration in dimension 31

On 12 December 2026 a joint exchange raised the [251,536-point parent](../dim29-31-antipodal-recombination/) by **64**. Remove 472 rows and insert 536. The [full coordinates](data/coordinates.npz) and [exchange](data/exchange.npz) are integer numerators. Divide each row by √128 for unit vectors.

## Construction

Split the coordinates into the octad I = {0, 2, 4, 5, 6, 10, 11, 23}, its complement J in the first 24 coordinates and the last seven coordinates T. Indices start at zero. The key family consists of triples (a, b, t) with squared norms (32, 32, 64).

* Project the norm-squared-128 Leech shell onto I and keep the 240 distinct projections of squared norm 32.
* Take the 4,320 shell vectors supported on J and halve them to obtain b.
* For t use ±8 on one axis or ±4 on each of four axes. This gives 14 + 560 = 574 tails.

The parent permits 108 individual insertions from these 595,123,200 candidates. They have only four distinct pairs (a, t). Within a group the common component has squared norm 96. Two points require b·b′ ≤ −32, so their J components must be opposite. The four groups have 16, 10, 10 and 16 opposite pairs, and all cross-group products are at most 64. Thus **eight** is the exact maximum number of simultaneous insertions from this family with the parent fixed. There are 25,600 ways to attain it.

Allowing removals gives a larger gain. The search kept low-conflict candidates together with midpoint lifts and single-block heads, and treated products above 64 as edges of a conflict graph. After local exchanges, we combined solutions and their negatives by bipartite matching on the rows where they differed. Repeating the search around the larger configurations and dropping changes with zero net gain gave this exchange.

| Squared norms on I, J, T | Removed | Inserted |
|---|---:|---:|
| 32, 32, 64 | 0 | 219 |
| 32, 64, 32 | 160 | 157 |
| 64, 32, 32 | 74 | 154 |
| 64, 0, 64 | 230 | 6 |
| 64, 64, 0 | 8 | 0 |
| **Total** | **472** | **536** |

## Verification

Run the following commands here with Python and NumPy.

```sh
OPENBLAS_NUM_THREADS=1 python verify.py
OPENBLAS_NUM_THREADS=1 python verify.py --precision 64
OPENBLAS_NUM_THREADS=1 python scan.py
python final.py
```

The first two commands reconstruct the exchange using the hash-pinned parent. They check all 134,713,684 distinct pairs involving an insertion in signed 64-bit integer arithmetic. The shared [geometry checker](../dim27-31-joint-refills/verify_geometry.py) independently verifies the full archive, including distinctness, norms and all **31,651,154,200 unordered pairs**. Integer products and every partial sum have magnitude at most 31 × 16², below the exact integer limit in either precision. The actual 125,336 opposite pairs and 928 unpaired points determine the coverage. The maximum distinct product is 64. See the [verification receipt](data/verification.json).

The last command reads the registry count. The optional third command reproduces the fixed-parent enumeration. It groups existing rows by their I and T coordinates, tabulates the largest J contribution per group and checks the surviving rows directly. The full witness check is independent of the search. See the [25D–31D comparison and input instructions](../../../research/25-31-mixed-search-20261212/).
