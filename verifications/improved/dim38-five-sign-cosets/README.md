# Five sign cosets give 710,652 kissing points in 38D

The [earlier construction](../dim38-40-projective-sign-layers/) uses 512
sign vectors on a projective line. Replacing that layer by a nonlinear
code of size 640 gains **128 points**. The other layers keep their
coordinates. This is a lower bound. Optimality is open.

| Layer | Points |
|---|---:|
| Four dense banks | 262,144 |
| Even signings of 3,477 octads | 445,056 |
| Four roots on each of 703 pairs of axes | 2,812 |
| Five cosets of 128 signs | 640 |
| **Total** | **710,652** |

## Construction

Use the [two projective lines](../dim38-40-two-projective-lines/) shortened
at both infinities. Place the first line on the three body blocks given
by masks 66571993088, 302007313 and 67306208, followed by axis 1. Within
each block take axes in increasing order, with bit zero for axis zero.
Map the second line to the remaining axes in increasing order. The dense
banks use the square offsets from the earlier sign construction.

Work in the binary space on 20 positions with even parity on consecutive
blocks of lengths 5, 6, 7 and 2. In this space we searched over subspaces
of minimum weight at least six. For each subspace we excluded the cosets
containing a word of weight below six and sought representatives whose
pairwise XORs avoid all excluded cosets. The certificate uses the span
of seven masks and five translations, all in [verify.py](verify.py).

The resulting 640 words have distance at least six. Puncture at position
19, then flip positions 0, 5 and 11. The distance is at least five, so
the product of two distinct sign rows is at most 19 − 2 × 5 = 9.
Each dense row has even negative parity on each of the first three blocks.
Each new row has odd parity there. These three disagreements bound their
product by 13, and 4 × 13² ≤ 19 × 40. An octad meets the line in at most
six positions. A root contributes at most four. Both products meet the
cutoff at squared norms 8 and 19. Normalize every row to unit length.

## Replay

From this directory run `python verify.py` with Python 3.10+ and the
standard library. It rebuilds the parent layers, checks all coset
differences, and tests the punctured words and the population ledger.

The optional coordinate check evaluates **252,512,777,226** unordered
pairs. It reads only the exported rows and uses exact integer comparisons,
including for products involving the two irrational head coordinates.
The following commands require a C++20 compiler. The OpenMP flag is optional.

```sh
python export.py points38.bin
g++ -std=c++20 -O3 -march=native -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs points38.bin
```

The file contains 710,652 rows of 38 signed bytes in the table order,
without a header. In the first 262,144 rows multiply the last two entries
by √2 before normalization. All remaining entries use unit scale.
The SHA-256 digest of the exported file is
`049485fce77e395777f5246a5e2fe675a21837944bd2f303b92e17e5b92556d1`.
