# Three-root packets on four E8 blocks

A single 32-dimensional section with 428,480 points supports all three configurations. Each extra direction carries a different selection of packets. Every packet contributes 128 points and every direction contributes two poles.

| Dimension | Packets on each line | Poles | Points | Previous repository bound | Gain |
| ---: | --- | ---: | ---: | ---: | ---: |
| 33 | 86 | 2 | **439,490** | 430,530 | +8,960 |
| 34 | 83, 76, 49 | 6 | **455,110** | 432,836 | +22,274 |
| 35 | 49, 49, 81, 80, 76, 76 | 12 | **481,100** | 456,472 | +24,628 |

The comparisons are with the [orthogonal extensions](../dim32-34-e8-tournaments/) and the [35D octad exchange](../dim35-reciprocal-star-exchange/). These are lower bounds.

## Replay

Run the following commands in this directory with Python and NumPy. The first command alone proves the bounds. The second reproduces the candidate enumeration used in discovery.

```sh
python verify.py
python pool.py
```

[verify.py](verify.py) uses the [local alphabet and coordinate writer](../dim32-34-four-e8-blocks/verify.py). The inputs are [section.json](section.json), the three lists [d33.json](d33.json), [d34.json](d34.json), [d35.json](d35.json) and the [population ledger](claims.json). The search and any previously exported points are unnecessary.

To check every pair directly, use a fresh output directory and a C++17 compiler. OpenMP is optional.

```sh
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
export OMP_NUM_THREADS=8
./check_pairs 33 439490 points/d33.bin
./check_pairs 34 455110 points/d34.bin
./check_pairs 35 481100 points/d35.bin
```

Each file is a sequence of rows of exactly $d$ signed bytes without a header. The first 32 entries are ordinary integer coordinates. The final entries are coefficients in the bases specified below. All rows have squared norm 32. Divide the Euclidean coordinates by $\sqrt{32}$ for unit vectors.

| Dimension | Unordered pairs | Maximum inner product | Pairs attaining it |
| ---: | ---: | ---: | ---: |
| 33 | 96,575,510,305 | 16 | 707,355,904 |
| 34 | 103,562,328,495 | 16 | 719,482,566 |
| 35 | 115,728,364,450 | 16 | 741,352,984 |

## The common section

Use the [four-block alphabet](../dim32-34-four-e8-blocks/#the-block-alphabet). A byte $x+16s$ represents two four-bit vectors in $\mathbb F_2^4$. A root label has $x\cdot s=1$ and two opposite lifts of squared norm eight. A nonzero label with $x\cdot s=0$ has 16 lifts of squared norm 16. Zero lifts only to zero. A word means the full Cartesian product of its four lift sets.

The construction starts with the [tournament method](../dim32-34-e8-tournaments/) at commit `a27277e`. A new search changed 56 of the 1,600 representatives and reversed 43 of the 420 arrows. The section has the same population. Its certificate records both choices explicitly.

* Use twice any of the 240 local roots in a single block. Also put the same label $16s$ with $s\ne0$ in any two blocks, leaving the others zero.
* For each nonzero $x$ sort its eight root labels numerically. Read the corresponding mask in `orientations` from the least significant bit, one bit per unordered pair in lexicographic order. A one directs the arrow towards the larger label and a zero towards the smaller.
* Choose a block $i$. For a root $a$ over $x$, put label $x$ at $i$, zero at the opposite position and $a$ at both neighbors. For an arrow $a\to c$, use label $x\mathbin{\mathrm{xor}}a\mathbin{\mathrm{xor}}c$ at $i$. Put $c,a$ on any directed edge of the cycle through the other three positions in increasing order and zero in the remaining position.
* Each eight-digit string in `four` gives four root labels in hexadecimal. Use this word and the word obtained by rotating two places.

The four populations sum to $4\cdot240+90\cdot256+5520\cdot64+3200\cdot16=428480$. Every extra coordinate in the section is zero.

## The new layers

Each six-digit string is a sequence of three hexadecimal bytes $(p,h,b)$. Write $h=x+16r$ with $x,r\ne0$ and $x\cdot r=0$. The middle root $b$ has low nibble different from $x$, and the bitwise sum of $b$ and $h$ is also a root label.

Among the arrows over $x$, take the four with $a\mathbin{\mathrm{xor}}c=16r$. For each arrow $a\to c$ form the word $(0,a,b,c)$ if $p=0$, or $(a,b,c,0)$ if $p=3$. Include its rotation by two positions. This gives eight words with eight lifts apiece. Append both signs of the vector $u$ for the selected line to each lift. The resulting 128 points all have squared norm $24+8=32$.

Each file lists one array per line in the following order. Add both poles with zero body and final coordinates $\pm2u$ once per line.

* In 33D use $u=(1)$ in a basis with Gram matrix $[8]$.
* In 34D use $(1,0),(0,1),(1,-1)$ in a basis with Gram matrix $\left(\begin{smallmatrix}8&4\\4&8\end{smallmatrix}\right)$. One Euclidean realization has basis vectors $(\sqrt{8},0)$ and $(\sqrt{2},\sqrt{6})$.
* In 35D use $(2,2,0),(-2,2,0),(2,0,2),(-2,0,2),(0,2,2),(0,-2,2)$ in an orthonormal basis.

## Search and proof

[pool.py](pool.py) filters all $4\cdot120^3=6{,}912{,}000$ three-root words against the section. It retains 162,274 words, including 94,080 partitioned into these packets. There are two placements, 105 choices of $h$ and 56 middle labels for each choice. All tests admit equality at inner product 16.

In the search a vertex specifies a packet and a line. To use two vertices, their largest body inner product must be at most $16-|u\cdot v|$. This threshold is 8 on the same line, 12 between lines at 60 degrees and 16 between perpendicular lines. We exchanged groups of conflicting vertices and greedily refilled the selection. The final lists use only complete packets.

The proof computes a table of exact maximum products between all pairs of local lift sets. For two distinct product rows the maximum is the sum of four table entries and the product of the extra coordinates in the indicated metric. The factors are independent. For two distinct points in one product row, some factor changes lift, reducing the product by at least 16 from the diagonal value 32. The verifier checks this local inequality and all row pairs, so duplicates also fail. [check_pairs.cpp](check_pairs.cpp) independently reads just the signed coordinates, tests every norm and computes every off-diagonal product.

## Limit of this particular extension in 36D

Fix $(p,h)$. Any two packets with these parameters use the same outer root pair for a given arrow. Choose identical outer lifts and signs of the middle roots giving a nonnegative middle product. The bodies then have product at least 16. Since both signs of each extra vector occur, different packets with these parameters require mutually orthogonal lines. Thus each of the $2\cdot105$ parameter pairs can occur at most four times in four extra dimensions. With this 428,480-point section, only the stated complete packets and the 24 poles from the twelve lines of $D_4$, the total is at most $428480+840\cdot128+24=536024$. This restriction leaves open other types of words, partial packets and different sections.
