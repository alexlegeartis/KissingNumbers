# Shortening QR48 on a dodecad gives 775,548 points in 38D and 1,016,212 in 39D

Choose the twelve deleted coordinates to be the support of a weight-twelve codeword (a dodecad). This makes one of the twelve equations on the signs redundant. Each allowed pattern now yields **8,192** bodies in 36 coordinates. A square in two extra coordinates carries 40 patterns. An octahedron in three extra coordinates carries 56.

| Dimension | Patterns by vertex | Dense points | Signed octads | Roots | Total | Gain |
|---:|---|---:|---:|---:|---:|---:|
| 38 | 12, 10, 10, 8 | 327,680 | 445,056 | 2,812 | **775,548** | +64,512 |
| 39 | 12, 10, 9, 9, 8, 8 | 458,752 | 554,496 | 2,964 | **1,016,212** | +64,512 |

The earlier [38D](../dim38-projected-line/) and [39D](../dim38-40-projective-sign-layers/) constructions each used a different binary code for the dense layer and 1,024 extra sign vectors on projective lines. We replace both of those parts. The dense layer alone grows by 65,536 points in each dimension. The sparse layers keep the [two projective lines](../dim38-40-two-projective-lines/).

## Reconstruct the binary code

Generate 47 binary rows of length 48. Row $i$ has ones in column 47 and in the columns $i+j^2 \pmod {47}$ for $1\le j\le46$. Start numbering at zero. Take their binary span. This is the extended quadratic residue code QR48. The [earlier QR48 calculation](../../../research/20261204-dim40-arbitrary-qr-body-cosets/) uses the same cyclic generators.

Mark the coordinates

    3 6 7 8 9 13 14 16 32 34 37 44

in that order. Write a word as $(m,b)$ with the pattern $m$ on the marks and the body $b$ on the remaining coordinates in increasing order. The projection onto the marks is the even-weight subspace of dimension eleven. The full span has dimension 24. Consequently each even pattern occurs with $2^{13}$ distinct bodies. The verifier obtains these ranks by binary elimination and checks that the pattern of twelve ones can have zero body.

## Choose the patterns

Let $k$ be 2 or 3. Use centers $e_0,\ldots,e_{k-1}$, followed by their translates by $e_0+e_1+e_2+e_3$. A center claims its twelve neighbors at Hamming distance one. Give a pattern claimed twice or more to its first center. All claimed patterns have even weight. Outside the first four positions there are eight private choices per center. The first four positions alone contribute all eight even patterns. Thus the number of patterns is $16k+8$.

For each claimed pattern take all its bodies and replace 0 by 1 and 1 by −1. Append the head of its center. The first $k$ heads are the rows below. The remaining $k$ heads are their negatives in the same order.

* In 38D take $(6,8)/5$ and $(-8,6)/5$.
* In 39D take $(-2,4,4)/3$, $(4,-2,4)/3$ and $(4,4,-2)/3$.

The heads have squared length four and the first $k$ are orthogonal. Each dense point has squared length 40. Normalize every point separately.

## Check the angles

The QR48 minimum distance of twelve explains the construction. Within one center the marked patterns differ in at most two places. Centers with orthogonal heads differ in two places, and opposite centers in four. Consequently the three respective lower bounds on body distance are 10, 8 and 6. The head products are 4, 0 and −4. In all three cases $36-2d$ plus the head product is at most 20.

[verify.py](verify.py) checks this directly without assuming a distance table for QR48. It enumerates the 8,192 words in the shortened kernel and checks its minimum distance. For each pair of distinct patterns, XOR any two chosen lifts. All possible body differences are exactly the translates of this XOR by the kernel. The verifier computes their minimum weights.

The [projective generator](../dim38-40-two-projective-lines/verify.py) reconstructs 3,477 octads in 38D and 4,332 in 39D. No two share a five-set. Take all 128 even signings of the eight unit entries of each octad and all four signings of two entries of magnitude two on every coordinate pair. These points have squared length eight. Distinct signs on the same octad differ at least twice, different supports meet in at most four places, and all products involving a root in this sparse layer are at most four. For the mixed pairs the bound is $\sqrt{80}$. The largest eight absolute dense coordinates sum to at most $44/5$ in 38D and $26/3$ in 39D. Twice the largest two coordinates also gives a valid bound for the roots.

## Replay

The first command verifies the two [counts](claims.json) and the angle bounds with Python 3.10+ and its standard library. The remaining commands provide a separate exhaustive check with C++17 and optional OpenMP.

```sh
python3 -B verify.py
python3 -B verify.py --export points
g++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs points
```

The exported files contain consecutive signed bytes, one per coordinate, with no header. The integer scales are five in 38D and three in 39D. Divide each row by its Euclidean length to obtain unit vectors. [check_pairs.cpp](check_pairs.cpp) reads the coordinates alone. It groups identical tails and computes every product on the first 36 coordinates by counting common nonzero entries and differing signs. Its comparison uses both squared lengths.

| File | Unordered pairs checked | Pairs at 60° | SHA-256 |
|---|---:|---:|---|
| d38.bin | 300,736,962,378 | 578,593,760 | `5e45889d8de5a68922083b2cd379dbeb5b66f935a1434d2c066e7527853842a1` |
| d39.bin | 516,342,906,366 | 841,747,656 | `4f817e760b16e48f1e517facdef5ff7b28ee3460f2669eb942787a13c3b90de0` |
