# An antipodal configuration of 249,860 points in 30 dimensions

The starting point is [Takhanov's 249,856-point configuration, version 6](https://github.com/k-nic/KissingNumbers/blob/9478341e6dc8777b125f2e775f434b6d917e3d46/version6/certificates/dim30/r30_249856.npz).
A joint exchange gains **four points**. Seven further switches give
**124,930 opposite pairs** at the same size. Every row has squared
norm 128 in the ordinary Euclidean metric. Distinct rows have scalar
product at most 64.

## Reproduce both steps

Run from this directory with Python 3.10+ and NumPy. The extra C++17
check works directly on the exported coordinates. OpenMP is optional.

```sh
python verify.py --export points30.bin
g++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=12 ./check_pairs points30.bin
```

Read consecutive rows of 30 signed one-byte integers with no header
and divide by $\sqrt{128}$ for unit vectors. The verifier expands the
three selections in `design.npz`, checks the exchange and the four-cycles,
and verifies the pairwise angle bound. An optional
`--source /path/to/r30_249856.npz` compares every starting coordinate
against the pinned source file. The file digest and the digests of the
sorted coordinate lists are recorded separately in `claims.json`.

## How the exchange works

Split the 30 coordinates into an octad with zero-based indices
$(0,2,4,5,6,10,11,23)$, the remaining 16 coordinates of the Leech
lattice and six appended coordinates. The rows of `representatives`
use this block order. Bit $j$ in a sign mask selects the copy obtained
by negating block $i$ exactly when bit $i$ of $j$ is set. The verifier
restores the original coordinate order before sorting the rows.

We organized the octad and complement vectors into 135 pairs of
orthogonal frames. Each pair consists of eight octad lines and sixteen
complement lines. In the search we held the regular frame assignments
fixed and reconsidered the remaining frames together with both layers
of squared tail length 64. Besides the original products, candidates
include a midpoint of two orthogonal vectors on one side together with
a vector of the other frame. The tail has two entries of magnitude four.

We grouped rows that differ by block signs and kept the actual
cardinalities of partially occupied groups. When one group contains
all its signs, its largest scalar product with any signed copy of
another representative is the sum of the three absolute block products.
This gives a weighted conflict graph. Inserting a group can evict
several others and make new choices available. After repeated exchanges
we discarded 68 connected components with zero net gain. One connected
exchange remained, removing 1,098 rows and adding 1,102.

| Squared lengths of the three blocks | Removed | Added | Net |
|---|---:|---:|---:|
| 64, 64, 0 | 166 | 144 | −22 |
| 32, 64, 32 | 696 | 670 | −26 |
| 64, 32, 32 | 216 | 264 | +48 |
| 64, 0, 64 | 20 | 20 | 0 |
| 0, 64, 64 | 0 | 4 | +4 |
| **First exchange** | **1,098** | **1,102** | **+4** |

The 28 unpaired rows in `traded` form seven disjoint four-cycles when
two rows are adjacent for scalar product below $-64$. Keep one side of
each bipartition and replace the other side by the opposites of the
kept rows. Those opposites are compatible with every paired row by
symmetry. The bipartition guarantees the bound among the remaining rows.
Relative to the original input, `current` removes 1,112 rows and adds
1,116.

## Exact checks

The Python test uses one representative per opposite pair and checks
absolute scalar products between representatives. All products and
partial sums are integers of absolute value at most 128 by
Cauchy–Schwarz, so binary32 matrix multiplication is exact. Separate
checks cover all rows present only in the two earlier selections.
The C++ verifier checks **31,214,884,870** unordered pairs of the final
configuration with integer arithmetic. It finds **381,002,944** contacts
at the maximum scalar product 64.
