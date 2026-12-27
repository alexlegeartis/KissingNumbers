# 275,710 points in dimension 31

The construction uses three copies of $E_8$ and a seven-dimensional section
of a fourth copy. The resulting set is antipodal. Every point has squared
norm 32 and every two distinct points have scalar product at most 16.
This gives a lower bound of **275,710** for the kissing number in dimension 31.

The gain is **19,194** over the [three-octad construction](../dim31-three-octads/)
and **20,558** over the 255,152 listed in the [26 December comparison](../../../upper_bounds/cohn_20261226_2121.json).

## What changed in the section

Intersecting the [428,480-point configuration](../dim32-34-e8-tournaments/)
with the hyperplane below gives 255,502 points. Some three-block products
disappear entirely in the section. We can then fill previously occupied
positions with other products. A matching on each of 2,160 small cycles
chooses which products to keep. This allows 366 more products of size 64
while giving up 201 products of size 16. The net gain over the intersection
is $366\cdot64-201\cdot16=20{,}208$.

| Nonzero blocks | Product size | Direct section | New count | New points |
| --- | ---: | ---: | ---: | ---: |
| One doubled root | 240 | 3 | 3 | 720 |
| One doubled root in the section | 126 | 1 | 1 | 126 |
| Two heavy labels | 256 | 45 | 45 | 11,520 |
| Two heavy labels including the section | 192 | 21 | 21 | 4,032 |
| One heavy label and two roots | 64 | 2,829 | 3,195 | 204,480 |
| One heavy label in the section and two roots | 48 | 644 | 644 | 30,912 |
| Four roots | 16 | 1,696 | 1,495 | 23,920 |
| **Total** | | **5,239** | **5,404** | **275,710** |

The 1,495 lines of `four.txt` specify the four-root products, one byte per
block in hexadecimal. Everything else follows from them. The generator and
both checks work without the 32D files or the search program.

## Reproduce the result

Run the following commands in this directory with Python 3.10 or later,
NumPy and a C++17 compiler. The C++ check can run serially if OpenMP is
unavailable.

```sh
python verify.py --export points31.bin
g++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=16 ./check_pairs points31.bin
```

The binary file has 275,710 consecutive rows of 31 signed one-byte integers
with no header. For ordinary Euclidean coordinates, **multiply the last
entry of every row by $\sqrt{2}$**. Divide the entire row by $\sqrt{32}$
to obtain unit vectors. Equivalently, keep the integers and use the exact
metric $\operatorname{diag}(1,\ldots,1,2)$.

```python
import numpy as np
x = np.fromfile("points31.bin", dtype=np.int8).reshape(-1, 31).astype(float)
x[:, -1] *= np.sqrt(2)
x /= np.sqrt(32)
```

The Python check computes a table of exact maximum scalar products between
each pair of local groups in each block. For different words it sums the
four entries in the tables. Within a word, changing any one lift decreases
the scalar product by at least 16, which the check verifies inside each
local group. This covers all pairs. The check also expands the products and
tests every norm and the SHA-256 digest in `claims.json`.

The independent C++ check reads only the binary coordinates. It repeats
the last coefficient to evaluate the metric and tests all **38,007,864,195**
unordered pairs directly. It finds **377,568,624** pairs at scalar product
16 and **137,855** pairs at scalar product −32.

## Local groups

In the doubled $E_8$ lattice the eight integer coordinates have common
parity and sum divisible by four. Enumerate the vectors of squared norm at
most 16. Pair each vector with the eight rows of `DUAL` in `construct.py`,
divide by four and reduce modulo two, with the first bit least significant.
Write the label as $x+16y$ with four-bit $x,y$. The binary dot product
$x\cdot y$ distinguishes the two kinds of nonzero labels.

* The zero label gives only the origin.
* A root label has $x\cdot y=1$ and two opposite lifts of squared norm 8.
* A heavy label has $x\cdot y=0$, is nonzero and has 16 lifts of squared norm 16.
* A separate symbol gives all 240 doubled roots of squared norm 32.

Keep only lifts perpendicular to $n=(-1,1,-1,1,1,1,1,1)$ in the fourth
block. This leaves 63 root labels with two lifts each, 63 heavy labels
with 12 lifts each, the origin and 126 doubled roots. Reflect in the
hyperplane perpendicular to $r=n+2e_3-2e_8$ using one-based indices.
The reflection sends $n$ to $-2e_3+2e_8$. The third and eighth coordinates
are now equal, so the generator stores their common value just once, last.

## From labels to products

Each word denotes the full Cartesian product of its four lift sets.
Discard products with an empty factor. Include a doubled root at each
position with zeros elsewhere. For each pair of positions put the same
nonzero label $16y$ in both positions and zeros elsewhere.

For the three-block products, fix the position of the heavy label and
write the remaining positions as $i<j<k$. For each $1\le x\le 15$ choose
an unordered pair $a,b$ of the eight root labels with low nibble $x$,
allowing equality. Place $x\oplus a\oplus b$ in the heavy position.
Read the following vertices in cyclic order.

$$
(i,a),\ (j,b),\ (k,a),\ (i,b),\ (j,a),\ (k,b).
$$

For $a=b$ use only the first three vertices. Each edge puts the two
indicated roots in their positions and zero in the remaining position.
This gives 1,680 hexagons and 480 triangles. The edge weight is the size
of the product. Remove edges incompatible with any word of `four.txt`.
Enumerate the matchings of each cycle and take one of maximum weight,
breaking ties by the order in `matchings`. The generator checks that
every cycle still attains its maximum weight before the removals.
The final pair test checks compatibility across all cycles as well.

## Finding the certificate

There are $120^3\cdot63=108{,}864{,}000$ possible four-root words. Keep
track of the maximum-weight matchings allowed by each word on every cycle.
A word that eliminates every maximum on any one cycle can be discarded,
leaving 968,730 candidates. To accelerate local search, try candidates
affecting few cycles first. Maintain the intersection of allowed matchings
for every cycle as words enter and leave the set. Two words may be
compatible individually with a cycle while collectively blocking every
maximum. The search also checks scalar products between four-root words.
Random insertions, removal of conflicting words and restarts produced
the supplied list. The result establishes a lower bound. Optimality
within this family remains open.
