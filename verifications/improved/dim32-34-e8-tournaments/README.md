# Tournaments on four E8 blocks

The 32D configuration contains **428,480 points**. A single list of 1,600 words determines two of its layers simultaneously. Changing the orientations of the triangles lets the four-root layer grow from 2,704 to 3,200 words with no reduction in the size of the triangle layer.

| Dimension | Lower bound | Gain over the [previous construction](../dim32-34-four-e8-blocks/) | Unordered pairs checked | Pairs at 60° |
| --- | ---: | ---: | ---: | ---: |
| 32 | **428,480** | 7,936 | 91,797,340,960 | 698,564,800 |
| 33 | **430,530** | 7,488 | 92,677,825,185 | 700,535,616 |
| 34 | **432,836** | 6,782 | 93,673,285,030 | 702,584,128 |

Both extensions preserve the full 32D section. All three constructions are antipodal. The 32D set is maximal under insertion of points from the same lattice shell. Larger configurations may still exist, including ones obtained by exchanging sets of points on that shell.

## Replay

From this directory run `python verify.py` with Python 3.10+ and NumPy. [verify.py](verify.py) imports the [local E8 alphabet and row writer](../dim32-34-four-e8-blocks/verify.py). All word data come from [orbits.txt](orbits.txt). The check covers the local lifts, all product pairs, the [population ledger](claims.json) and the [32D saturation test](saturation.py).

The optional direct check reads only coordinates. Use a fresh export directory.

```sh
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs points
```

[check_pairs.cpp](check_pairs.cpp) also works without OpenMP. Each `dN.bin` contains consecutive rows of N signed bytes without a header. The first 32 entries are ordinary integer coordinates. Multiply **each** extra entry by $\sqrt 8$ in an orthogonal basis. This convention differs from the previous 34D file. The squared norm is 32 and every inner product between different rows is at most 16. Divide the resulting coordinates by $\sqrt{32}$ for unit vectors.

## How the words determine the points

Write $L$ for the doubled E8 lattice of integer octuples with a common parity and sum divisible by four. Use the same [local labelling](../dim32-34-four-e8-blocks/#the-block-alphabet) by a byte $x+16s$, with $x,s$ in $\mathbb F_2^4$. The weight of zero is zero. A root label has $x\cdot s=1$, weight one and two lifts. All other nonzero labels have weight two and 16 lifts. In both cases each lift has squared norm eight times the weight. A word contributes the Cartesian product of its four lift sets.

| Sorted weights | Words | Points per word | Total |
| --- | ---: | ---: | ---: |
| 0004 | 4 | 240 | 960 |
| 0022 | 90 | 256 | 23,040 |
| 0112 | 5,520 | 64 | 353,280 |
| 1111 | 3,200 | 16 | 51,200 |

The axial group of weight four consists of twice the 240 roots of $L$. Put it in one block at a time. For 0022 put the same label $16s$ with $s\ne0$ in any two blocks.

### Read the square before building the triangles

Each row in the certificate is four hexadecimal bytes. Also include its rotation by two positions. Around the square, the low nibbles have cyclic pattern $x,x,z,z$ with $x\ne z$. In this cyclic order write the root pairs as $a,b$ and $c,d$. The high nibbles in the first pair are perpendicular to $z$ and those in the second are perpendicular to $x$.

For each nonzero $x$ the eight root labels with low nibble $x$ are the vertices of a tournament. An ordered pair of distinct labels $a,b$ read around the square requests the arrow $a\to b$. Apply the same rule to the other pair. The 1,600 representatives force 372 of the 420 arrows, with no contradictions. For each unused comparison direct the arrow from the label with a one at the least significant differing bit to the label with a zero there.

Choose the heavy block $i$. Read the three other block indices in increasing cyclic order. For each directed triangle edge $j\to k$ and each tournament arrow $a\to b$ with $a=x+16s$ and $b=x+16t$, put

$$
x+16(s+t)\text{ at }i,\qquad b\text{ at }j,\qquad a\text{ at }k,
$$

where $s+t$ is binary addition. The reverse order on the triangle prevents it from matching both roots of the ordered pair on the square. For an equal pair $a=b$, use only the triangle edge missing the position opposite $i$, and put $x$ at $i$. This gives $4(3\cdot420+120)=5{,}520$ triangle words. The four-root layer has 480 representatives with both pairs equal and 1,120 with both pairs unequal.

### Search

For each unordered pair of distinct low nibbles, fixing their positions leaves four choices of high nibble at each block from two binary linear equations. There are two adjacent pairings of the square and we identify half-turns. This gives $\binom{15}{2}\cdot 2\cdot4^4=53{,}760$ candidates. We joined candidates if their arrows disagreed or if any of their lifts could be too close. The search first selected entire orbits, then allowed exchanges of individual representatives.

One successful group of order 24 acts by $x\mapsto Mx$, $s\mapsto M^{-T}s$. In least-significant-bit order its three generators have columns written as integers $(1,2,5,8)$, $(1,2,6,9)$ and $(2,3,8,12)$. A selection of 1,488 representatives under this group led to 1,600 after removing the symmetry constraint. Replay requires only the final list.

## Extra coordinates

Use one or two new orthogonal axes with basis vectors of squared norm eight. On the first axis let $s=1$, and on the second let $s=2$.

* On each axis add both poles with coefficient $\pm2$ and a zero head.
* For every block $i$ and every $x$ with $x\cdot s=1$, put the heavy label $x$ at $i$ and the root label $x+16s$ at the opposite position. Use both signs of the unit coefficient on this axis.
* In 34D also put the heavy label $4$ on any one block and use all four sign choices $(\pm1,\pm1)$ on the axes.

Each axis adds $2+4\cdot8\cdot32\cdot2=2{,}050$ points. The last rule adds another $4\cdot16\cdot4=256$.

## Exact distance and saturation checks

The minimum squared distance of two different products is the sum of their four local minima and the squared distance between their fixed extra coordinates. Within a product any changed local lift contributes at least 32. The verifier obtains the minima from the actual octuples and checks every sum. It reuses the established 32D section for the extensions.

Run `python saturation.py` to repeat just the insertion test. It covers the 4,858,169,280 vectors of squared norm 32 in $L^4$. For each candidate $v$ it suffices to find a retained point with dot product strictly above 16, possibly $v$ itself. For a candidate block in $G_a$ and a retained lift set $G_b$ use

$$
B(a,b)=\min_{p\in G_a}\max_{q\in G_b} p\cdot q .
$$

This order of quantifiers covers a **single** prospective point even if other lifts of its word would be unusable. The retained product can choose its four lifts independently.

1. Any block of squared norm 24 or 32 has dot product above 16 with an axial point. The check enumerates all 6,720 and 17,520 local vectors respectively.
2. The two-heavy products cover every pair of heavy blocks. They also exclude some combinations of a heavy block and one root. For any fixed heavy label and position there is at most one position left for a root that survives and does not already occur there with that heavy label. A shared heavy label and root contribute $16+8$ before the other blocks.
3. For the $120^4$ four-root words, first test the four projections onto three positions against the triangle products. A sum above 16 requires an exact match to at least one of the triangle's two root labels. The resulting Boolean tables leave 42,000 words. For each one a retained four-root product has a sum of local bounds above 16.
