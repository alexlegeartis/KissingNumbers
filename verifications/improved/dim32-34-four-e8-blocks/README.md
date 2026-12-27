# Four E8 blocks in 32–34 dimensions

The 32D construction uses 8,318 Cartesian products of small sets of integer vectors. The two higher-dimensional configurations each contain that whole section. All three are antipodal.

| Dimension | Points | Previous repository bound | Gain | Unordered pairs | Pairs at 60° |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 | **420,544** | 353,024 | 67,520 | 88,428,417,696 | 680,267,936 |
| 33 | **423,042** | 375,804 | 47,238 | 89,482,055,361 | 681,519,360 |
| 34 | **426,054** | 404,284 | 21,770 | 90,760,792,431 | 683,006,950 |

The comparisons agree with the [26 December 2026 table](../../../upper_bounds/cohn_20261226_2121.json).
These are lower bounds. The construction uses no previous coordinate files.

## Replay

From this directory run `python verify.py` with Python 3.10+ and NumPy. The script constructs all block sets, checks their multiplicities and norms, and computes the exact minimum squared distance of every pair of products. It checks the resulting populations against [claims.json](claims.json).

To expand the points and independently test every unordered pair, run

```sh
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs points
```

The optional C++17 check also works without OpenMP. It reads only the three exported coordinate files and uses integer arithmetic. Each file `dN.bin` contains consecutive rows of N signed bytes without a header. Choose a fresh output directory for each export.

The first 32 coordinates use the ordinary dot product. The extra coordinates are basis coefficients. In 33D the additional basis vector has length $\sqrt{8}$. In 34D the two basis vectors are $(\sqrt{8},0)$ and $(\sqrt{2},\sqrt{6})$. Thus their Gram matrix has diagonal 8 and off-diagonal 4. Every row has squared norm 32. Dividing by $\sqrt{32}$ gives unit vectors with inner products at most $1/2$ between distinct rows.

## The block alphabet

Use the doubled E8 lattice, the integer octuples with all coordinates of the same parity and coordinate sum divisible by four. Enumerate the vectors of squared norm at most 16. The 2,401 vectors consist of zero, 240 doubled roots and 2,160 vectors of squared norm 16.

Label a vector $v$ by the eight bits $(v\cdot d_i)/4\bmod 2$ in increasing order of significance. The $d_i$ are the rows of `DUAL` in [verify.py](verify.py). Write a label as $x+16y$ with four-bit $x,y$. The binary dot product is denoted by $x\cdot y$. Each label represents **all** its lifts.

| Label | Weight | Squared norm | Number of lifts |
| --- | ---: | ---: | ---: |
| Zero | 0 | 0 | 1 |
| $x\cdot y=1$ | 1 | 8 | 2 |
| Nonzero with $x\cdot y=0$ | 2 | 16 | 16 |

There is one special group, indexed by 256, consisting of twice each of the 240 doubled roots. Its squared norm is 32.

## Building the 32D code

Number the blocks 0 to 3. All sums of four-bit vectors below use XOR. A word means the full product of its four lift sets.

| Sorted weights | Words | Points per word | Total |
| --- | ---: | ---: | ---: |
| 0004 | 4 | 240 | 960 |
| 0022 | 90 | 256 | 23,040 |
| 0112 | 5,520 | 64 | 353,280 |
| 1111 | 2,704 | 16 | 43,264 |

1. Put the special group on any one block, leaving the others zero.
2. On any two blocks use the same label $(0,t)$ with $t\ne 0$, leaving the others zero.
3. Choose a block $i$ and use the label $(x,r)$ there with $x\ne0$ and $x\cdot r=0$. Read the other three block indices in increasing cyclic order. On a directed edge $j\to k$ of this triangle use $(x,s)$ and $(x,s+r)$ respectively with $x\cdot s=1$. The last block is zero.
   * For $r=0$, use only the edge missing the block opposite $i$, numbered $i\mathbin{\mathrm{XOR}}2$. This gives eight choices.
   * For nonzero $r$, use all three edges. Require the bit of $s$ at the least significant set bit of $r$ to be zero. At each vertex the incoming labels have that bit set and the outgoing ones have it clear. This separates adjacent edges even though the heavy label is the same. Each edge gives four choices.

   The count is $4\cdot15\cdot(8+7\cdot3\cdot4)=5{,}520$. These first three rules alone give 377,280 points.
4. Each line of [orbits.txt](orbits.txt) gives four consecutive hexadecimal bytes $a,b,c,d$. Include both $(a,b,c,d)$ and $(c,d,a,b)$. The 1,352 representatives give 2,704 words.

### A distance proof for the first 377,280 points

Let $L$ be the doubled lattice above. The label map is linear modulo two. All 256 labels occur on the short vectors, so its kernel is $2L$ by the index $[L:2L]=256$. Different lifts of one label therefore have squared distance at least $4\cdot8=32$. The difference of vectors with unequal labels has squared norm at least eight times the weight of the XOR of their labels, by the short-vector table. For this argument give the special group label zero, since its vectors lie in $2L$.

It suffices to show that any two distinct ordinary words in rules 2 and 3 have a difference of weight at least four. The axial points of rule 1 are mutually separated in $2L^4$, and each ordinary word has weight four relative to zero.

* Two rule 2 words on the same pair of positions differ by two weight-two labels. On different pairs, the two unshared positions already contribute at least four.
* When a rule 2 pair lies in a rule 3 triple, the difference has the same nonzero first half $x$ on all three positions. Its second halves sum to zero. The number of weight-one labels is even, giving total weight at least four. If the pair meets the triple only once, the unshared positions already suffice.
* For rule 3 words on the same triple, distinct first halves give the same even-parity argument. Equal first halves force all nonzero differences to have weight two. There are at least two such differences since the second halves sum to zero.
* For different triples and distinct first halves all four differences are nonzero. With equal first halves, the two unshared positions contribute at least two. Any difference on a common position adds two. If the common labels agree in both places, either both unshared positions carry weight two, or the same weight-two label occurs in a common position. The latter would require two edges of its triangle to use the same label at their shared vertex, which rule 3 excludes.

This proves a strict improvement over 353,024 before the independent set search. For the larger count the verifier checks all four rules together.

### Finding the fourth layer

The first three rules leave room for words of four weight-one labels. For a reproducible candidate pool, use ordered distinct nonzero $x,z$. Take $s,t$ with $x\cdot s=x\cdot t=1$ and $z\cdot s=z\cdot t=0$. Allow $s=t$. Otherwise require the bit of $s$ at the least significant difference between $s$ and $t$ to be one. Choose $u,v$ by the same rule with $x,z$ interchanged. Form

$$
((x,s),(x,t),(z,u),(z,v))
$$

and its cyclic shift by one place. This gives $15\cdot14\cdot10^2\cdot2=42{,}000$ candidates. Group them into pairs by the shift by two. Join two pairs by an edge if any products in them have squared distance below 32. An independent set search with single replacements and exchanges of several pairs yielded the stored selection. Its feasibility can be checked directly, with no search assumptions or optimality claim.

## Extensions

Take one extra line in 33D, or the three lines represented by $(1,0),(0,1),(1,-1)$ in the 34D coefficient basis. For every representative $u$, include both poles $\pm2u$ with a zero head. For each row of [tail33.txt](tail33.txt) or [tail34.txt](tail34.txt) use the zero-based line index followed by a four-byte word of weights 0111 in some order. Take its eight lifts with both $+u$ and $-u$. These heads were selected from triples compatible with the 32D section. Each line needs squared separation at least 32 among its distinct heads. Different lines need at least 24 because the closest choices of signs contribute 8.

The two counts are $420{,}544+156\cdot16+2$ and $420{,}544+344\cdot16+6$.

## Why the short check suffices

For each local group the verifier checks directly that two distinct lifts have squared distance at least 32. Thus a pair of different points in one product is separated in at least one block. For two products with labels $a,b$, the minimum squared distance is exactly

$$
\sum_{i=0}^3 \min_{p\in G_{a_i},\ q\in G_{b_i}} \lVert p-q\rVert^2
+\lVert t_a-t_b\rVert^2,
$$

where $G$ denotes a lift set and $t$ the fixed extra coordinates. All four minima can be attained independently. The verifier computes the minima from the octuples, then checks the sum for every pair of different products, including products involving the special group and the poles. This also excludes duplicate points. It reuses the already checked 32D pairs for each extension. The separate [check_pairs.cpp](check_pairs.cpp) check expands the entire pair count in the table.
