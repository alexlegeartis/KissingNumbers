# Independent sign choices on cycles in 31, 34 and 35 dimensions

The [earlier 31D construction](../dim31-35-e8-exchanges/) kept 16,398 points fixed and used groups of 16 or 8 for all other points. The new count **277,618** exceeds the fixed part by 261,220, which is 4 modulo 8. This size is impossible with those group sizes and the same fixed part. Splitting the signs at the two ends of an edge lets us take smaller groups while keeping every antipode.

| Dimension | Previous here | New lower bound | Gain here | [LoopOPT table](https://github.com/YUYING07/LoopOPT/blob/2b988c1d7127a49767b2a64466d7b45f3e04d2b1/assets/kissing-numbers/comparison.md) | Gain over table |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 277,606 | **277,618** | +12 | 277,606 | +12 |
| 34 | 457,340 | **457,348** | +8 | 456,534 | +814 |
| 35 | 486,980 | **486,996** | +16 | 482,204 | +4,792 |

## Reproduce the bounds

Run the following in this directory with Python 3.10+ and NumPy. The first command suffices for all three bounds. The second reconstructs both generations of coordinates and compares the sets. The third exports into a fresh directory and checks the file digests in [claims.json](claims.json).

~~~sh
python verify.py
python compare.py
python verify.py --export points
~~~

[verify.py](verify.py) reconstructs Cartesian products in orthogonal blocks. It checks every norm and the minimum squared distance within each factor. For different products it sums the minimum squared distances between corresponding factors, including the tail. The [longer tails in 34D](../dim34-35-e8-tail-exchange/) use a separate exact comparison of inner products. Each squared norm is 32 and each squared distance between distinct points is at least 32. Dividing by $\sqrt{32}$ gives a spherical code with maximum inner product at most $1/2$.

The files contain signed bytes in row order without headers. Convert each row to Euclidean coordinates before normalizing.

* **31D** uses 31 bytes. Multiply the last entry by $\sqrt2$.
* **34D** uses 35 bytes. Keep the first 32 entries and map the last triple $(a,b,c)$ to $(\sqrt8 a+\sqrt2 b+4c,\sqrt6 b)$.
* **35D** uses 35 bytes directly.

The independent [C++17 checker](check_pairs.cpp) reads only these coordinates and checks every unordered pair. It compares $r+s\sqrt2$ with 16 using integer arithmetic, with the signs checked before squaring. OpenMP is optional.

~~~sh
c++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
export OMP_NUM_THREADS=8
./check_pairs 31 277618 points/d31.bin
./check_pairs 34 457348 points/d34.bin
./check_pairs 35 486996 points/d35.bin
~~~

| Dimension | Pairs checked | Pairs at 60° | Antipodal pairs |
| ---: | ---: | ---: | ---: |
| 31 | 38,535,738,153 | 380,451,570 | 138,809 |
| 34 | 104,583,367,878 | 719,012,042 | 228,674 |
| 35 | 118,582,308,510 | 743,836,580 | 243,498 |

## Reading the sign selections

Each line of [d31.txt](d31.txt), [d34.txt](d34.txt) or [d35.txt](d35.txt) contains six hexadecimal bytes. The first four select roots in the [doubled E8 alphabet](../dim32-34-four-e8-blocks/), with zero for a missing root. A root label $x+16y$ satisfies $x\cdot y=1$ over the binary field. In 31D intersect the fourth block with the hyperplane perpendicular to $(-1,1,-1,1,1,1,1,1)$ as in the [E7 section](../dim31-e7-hexagons/). The fifth byte is zero for a four-root product and otherwise numbers a [tail line](../dim33-35-e8-packets/) from one. Exactly four of these five bytes are nonzero.

The sixth byte selects antipodal pairs. Start with the first lift of each root and the listed tail representative. Hold the first nonzero factor positive. Use the three bits of an index $k$ from 0 to 7, least significant first, to negate the other nonzero factors in order. If bit $k$ of the sixth byte is set, take this point and its negative. Thus mask <code>ff</code> gives 16 points. The exceptional masks each give eight.

| Dimension | Partial words | Exceptional masks | Signs whose product is fixed in each partial word |
| ---: | ---: | --- | --- |
| 31 | 6 | <code>55</code>, <code>aa</code> | First and second blocks |
| 34 | 5 | <code>0f</code>, <code>f0</code> | First block and third tail line |
| 35 | 6 | <code>66</code>, <code>99</code> | Second and third blocks |

For example, <code>1313f82300aa</code> uses all eight combinations with opposite signs in the first two blocks. Their common label is <code>13</code>. The other two signs are free.

## Refilling the cycles

Keep the axial and two-heavy products. For the remaining three-block products fix a heavy position and two roots $a,b$ with the same low nibble $x$. The heavy label is the bitwise XOR of $x,a,b$. The other positions $i,j,k$ give a cycle of vertices

$$(i,a),(j,b),(k,a),(i,b),(j,a),(k,b).$$

Use the first three vertices only when $a=b$. Each edge puts one root in each endpoint block. For each opposite pair of lifts of the heavy label, fix one representative $p$ of squared norm 16. An edge has four possible pairs of root signs at $p$. Each choice includes the antipode at $-p$. Discard choices missing in the E7 section or incompatible with a selected word. This test takes the maximum absolute dot product against the word, accounting for its mask.

At a vertex, two incident edges cannot both use the same signed root at $p$. The common heavy vector contributes 16 and the common root contributes 8, exceeding the limit. Opposite signs at that vertex give product 8. Two different sign pairs on one edge differ in at least one root and have product at most 16. Nonadjacent edges have only orthogonal or disjoint light factors, since distinct roots with the same low nibble are orthogonal.

Assign each vertex sign independently to one of the two incident edges. Retain every allowed pair whose two signs are assigned to that edge. Any feasible set induces such an assignment, with unused signs assigned arbitrarily. Enumerating $4^3$ or $4^6$ assignments therefore gives an exact maximum **on that cycle and heavy line for the fixed words**. The final product check also covers all interactions across cycles and lines. The outer search over words was heuristic.

## Where the gains come from

The search first varied whole words, charging for lost edges after refilling the cycles. In 31D we screened four-root candidates from $120^3\cdot63$ choices. In 34D and 35D we kept the [previous poles and longer tails](../dim34-35-e8-tail-exchange/) and varied the triples too. We then split candidate words and edges by relative signs. With signs linked in positions $S$ and independent elsewhere, the maximum product between two such classes is

$$\left|\sum_{j\in S} c_j\right|+\sum_{j\notin S}|c_j|,$$

where $c_j$ are the signed contributions for representatives. This gives a conflict graph on smaller choices, weighted by the number of antipodal pairs. We searched for independent sets on changing subsets of this graph. The selected words and deterministic cycle calculation suffice to reproduce the results without the search.

| Dimension | Fixed points | Cycle points | Four roots | Three roots by tail line | Poles and long tails | Partially filled edges on heavy lines |
| ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 31 | 16,398 | 234,468 | 26,752 | — | 0 | 31 |
| 34 | 24,000 | 352,824 | 50,224 | 8,160, 11,008, 11,000 | 132 | 0 |
| 35 | 24,000 | 352,696 | 49,136 | 8,160, 8,192, 11,104 on each of four more lines | 396 | 2 |

In 31D we add 224 four-root points and lose 212 cycle points. In 34D the triples gain 24 points at the cost of 16 four-root points. In 35D the four-root layer gains 176 points, the cycles lose 144 and the triples lose 16. [compare.py](compare.py) measures the full exchange in a common coordinate basis.

| Dimension | Retained | Removed | Inserted | New total |
| ---: | ---: | ---: | ---: | ---: |
| 31 | 272,986 | 4,620 | 4,632 | 277,618 |
| 34 | 439,892 | 17,448 | 17,456 | 457,348 |
| 35 | 466,652 | 20,328 | 20,344 | 486,996 |

## Sharp bounds when the full words are fixed

Keep the axial and two-heavy points, poles, longer tails and **every word marked <code>ff</code>**. On the other five or six listed words and on **all** the cycle edges, allow arbitrary subsets of individual points, even without antipodal symmetry. No other words or points enter this comparison. The following maxima are exact under these assumptions. In the whole-word column, each exceptional word must be taken in full or omitted. The cycle edges still allow arbitrary subsets.

| Dimension | Fixed points plus cycle capacity | Whole words | Arbitrary signs | Gain from splitting |
| ---: | ---: | ---: | ---: | ---: |
| 31 | 277,598 | 277,614 | **277,618** | +4 |
| 34 | 457,308 | 457,340 | **457,348** | +8 |
| 35 | 486,964 | 486,988 | **486,996** | +8 |

Run <code>python bound.py</code> to check both bounds and reconstruct a witness for each column of maxima. [The proof checker](bound.py) uses integers only. Here is the argument.

**Cycle capacity.** With only full words present, a conflict with one sign choice of a cycle edge rules out the whole edge, since all block signs on a full word are free. Fix one heavy vector $p$ and let $t_i$ be the number of signs at vertex $i$ assigned to its next edge. The contribution on an available edge is at most $t_i(2-t_{i+1})$. This sum over available edges is affine in each $t_i$ separately. It attains its maximum with every $t_i$ equal to 0 or 2. Thus at most $4m$ points can use $p$, where $m$ is the maximum matching size of the available edges. The same applies independently to $-p$. The first numeric column adds $8m$ over all cycles and heavy lines to the fixed point count.

**Conflict inequalities.** Number the exceptional words from zero in file order. Write $x_i$ for the fraction of the 16 points chosen in word $i$. A conflicting pair of points from words $i,j$ implies $x_i+x_j\le1$. Indeed, apply all independent block sign flips and the overall tail sign flip to that pair. Each image remains a conflict, and each point of either word occurs equally often on its side. Averaging proves the inequality even for nonsymmetric selections. The same argument applies to a clique using a cycle edge, with the edge fraction measured out of eight.

**Charges to essential edges.** If removing an edge lowers $m$ by one, the other edges of that cycle and line contribute at most $8(m-1)$. If the edge point and one point from each word in a set $I$ form a conflict clique, the edge itself contributes at most $8(1-\sum_{i\in I}x_i)$. Thus the cycle loses at least $8\sum_{i\in I}x_i$ from its capacity. The checker verifies a different cycle and line for every such charge.

* In 31D, words 0, 1 and 5 each incur two charges and word 2 incurs one. The gain over the first column is at most $8x_2+16x_3+16x_4$. Words 2, 3 and 4 conflict pairwise. Weight their three inequalities for pairs $(2,3),(2,4),(3,4)$ by 4, 4 and 12. The sum gives at most **20** points, or **16** with binary choices.
* In 34D, the five conflicts form the cycle $0,1,4,2,3,0$. Adding the five inequalities gives $\sum x_i\le5/2$. This allows **40** points. Only two whole words fit, giving **32**. The five masks realize the half-integral solution by taking eight points from each word.
* In 35D, word 5 incurs two charges. Words 3 and 4 form a conflict clique with one essential edge. The gain is at most $16(x_0+x_1+x_2)+8(x_3+x_4)$. The first three conflict pairwise and the last two conflict with one another. This gives **32** points, or **24** with binary choices.

Any further improvement within these layers must change the fixed part or admit additional candidates. The general kissing numbers remain open.
