# Three active octads give 256,516 points in dimension 31

On 27 December 2026 this construction raised the repository lower bound by
**1,364**, from [255,152](../dim25-31-leech-recombinations/) to **256,516**.
The comparison uses [Takhanov's version 6](https://github.com/k-nic/KissingNumbers/tree/9478341e6dc8777b125f2e775f434b6d917e3d46/version6)
and the [26 December table](../../../upper_bounds/cohn_20261226_2121.json).
Both verification paths find 357,257,320 contacts in 32,900,100,870 unordered pairs.

## Reproduce the result

Run from this directory with Python and NumPy. The first command generates
the points from the binary Golay code and [design.txt](design.txt), checks
every pair and exports the coordinates. The C++17 check is optional and
uses only the exported bytes.

```sh
python -B verify.py --workers 8 --export /tmp/three-octads.bin
g++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o /tmp/check-octads
OMP_NUM_THREADS=8 /tmp/check-octads /tmp/three-octads.bin
```

The file holds 256,516 consecutive rows of 31 signed bytes each.
Divide each coordinate by √128 to get a unit vector. The SHA-256 digest
appears in [claims.json](claims.json).

```python
import numpy as np
x = np.fromfile("/tmp/three-octads.bin", dtype=np.int8).reshape(256516, 31)
unit = x.astype(float) / np.sqrt(128)
```

## Count

| Part | Number of choices | Change per choice | Total change |
|---|---:|---:|---:|
| Initial Leech shell | 1 | 196,560 | 196,560 |
| Groups acting on three octads | 20 + 20 + 9 | 1,024 | 50,176 |
| Exchanges between two octads | 21 + 18 + 18 | 64 | 3,648 |
| One octad and a tail | 3 × 63 | 32 | 6,048 |
| Pure tails | 42 | 2 | 84 |
| **Total** | | | **256,516** |

The two exchange steps remove 53,824 distinct points and supply 107,648.
The construction retains 142,736 points in the original 24-space.

## Why the block choice matters

The earlier [quaternary construction](../dim28-31-quaternary-frames/)
organizes midpoint replacements with one distinguished octad. Here all
three octads carry exchanges. Label the blocks 0, 1, 2 in the coordinate
order given in [construct.py](construct.py). Take the 196,560 minimal
vectors of the Leech lattice with squared length 32 and double their
coordinates. The seven remaining coordinates are called the tail.

For each choice of active octad, put it first by cyclically permuting the
three blocks. Among the resulting vectors, the rows whose first block has
squared length 64 form 135 Cartesian products. Each has eight orthogonal
axes in the first block and sixteen in the remaining two blocks, all with
squared length 64 and both signs. The first-block projections of the pure
octad points, divided by two, give 120 root lines of squared length 32.

Eight parity tests label these axes and roots. Take the inner products
with the rows of BASIS, divide by 16, reduce modulo two, and XOR the
corresponding entries in the block's row of LABELS. The three rows align
the labels of the blocks. A byte encodes a pair (x,y) as x + 16y.
Each nibble represents a vector in GF(4)² with its first coordinate in
the low two bits. Use 0, 1, 2, 3 for 0, 1, ω, ω², with ω² = ω + 1.

### The 49 groups

A line `group r x z i j` specifies the active block r, a seed with
x·z = 1 and two indices into the list D of tail lines. D consists of
4(eᵢ + eⱼ), 4(eᵢ − eⱼ) in that order for every lexicographically
ordered pair i < j from 0 through 6. All indices start at zero.

For every y with x·y in {0,1}, take the frame f = (x,y) and the two
root labels c = (ωx, ω²y + z) and c + f. Their representatives are the
two half-sums (u ± v)/2 of a pair of frame axes, up to order and sign.
For each signed complementary vector b, delete the four points with
first block ±u or ±v. Use the first root with tail D[i] and the second
with D[j]. In each case take both signs independently on the root and
tail. This gives eight new points. Eight frames with 32 choices of b
therefore gain 1,024 points.

The 15 nonzero x split into five triples {x,ωx,ω²x}. Four triples
have a representative with first field coordinate 1. In each of these
four triples, blocks 0 and 1 each take two groups on x, one on ωx and
two on ω²x. Block 2 takes three groups on each of 4, 8 and 12.
This gives 49 groups. Keeping a single active block in this prescription
allows at most three pairs of orthogonal tail lines per x in seven
dimensions, or 45 groups. The extra four groups account for 4,096 points
before the other layers are chosen.

### The 57 exchanges and remaining layers

A line `edge s y h p` fixes the eight axes of frame (0,y) in block s.
The next block modulo three uses root labels p and p XOR (16y).
Use tail lines 2h and 2h+1 from D. The remaining octad is zero.
The same exchange now has 16 choices of the signed fixed vector and
gains 64 points.

The final 63 tail lines of squared length 64 are seven coordinate
axes 8eᵢ and 56 lines supported on quadruples. Take the four-subsets
of {0,…,6} for which XOR of the four indices after adding 1 to each
vanishes. Use entries ±4 with the first sign positive. The `colors`
line partitions the 56 lines into eight orthogonal bases. For each
octad, `axes` assigns a frame (0,y) to each coordinate axis and
`bases` assigns a frame to each of the eight bases. Each line receives
the eight frame axes with independent signs on the octad and tail.
Finally include both signs of 2t for all 42 lines t in D.

## Verification

The finite choices were found by a search over tail assignments and
compatible exchanges. No solver or external point set is needed to replay
the proof. The generator checks the endpoint counts and membership in the
shell. Python checks the squared norms and all products, counting both
contacts and antipodal pairs. Every dot product has integer terms whose
absolute values sum to at most 128 by Cauchy–Schwarz, so binary32
matrix multiplication is exact. The C++ program uses integer arithmetic
on every pair without using the block structure or symmetry.
