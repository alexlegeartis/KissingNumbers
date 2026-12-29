# A sharp integer completion bound in 32 dimensions

Keep the **99,020 specified points** from the [431,840-point code](../../verifications/improved/dim31-35-e8-exchanges/). Even replacing all **332,820 other points** by arbitrary integer vectors of squared norm 32 cannot increase the size. The scalar product limit between distinct points is 16. The original code attains the bound.

The ambient shell contains **2,601,123,015,997,179,840** vectors, the coefficient of $t^{32}$ in $(1+2t+2t^4+2t^9+2t^{16}+2t^{25})^{32}$. New points may have any signs and need no product structure. The result leaves open larger configurations that omit even one of the specified points, or use other coordinates.

The [431,848-point configuration](../../verifications/improved/dim32-e8-trimmed-triangle/) omits 5,432 of these fixed points. Its verifier reproduces the comparison with `--compare`.

## Reproduce the result

Run the following command here on Linux with Python 3.10+, NumPy and a C++17 compiler with OpenMP. Adjust the thread count to suit the machine. The optional export writes zero-based row indices into the original signed-byte file in a new text file.

```sh
python verify.py --threads 16 --export-fixed fixed.txt
```

[The driver](verify.py) reconstructs the source code, checks all of its product distances, checks the coordinate digest against the original 32D result and locates every fixed point. It compiles [the enumerator](enumerate.cpp) in a temporary directory. The checks use integer arithmetic throughout. No optimizer or network access is needed.

## Fixed points

Use the [four-block alphabet](../../verifications/improved/dim32-34-four-e8-blocks/). A root label has two opposite lifts of squared norm 8. A heavy label has sixteen lifts of squared norm 16 on eight orthogonal lines. A nonzero label has the form $x+16r$ with four-bit $x,r$. Call $r$ the shift. Positions are numbered 0 through 3.

| Fixed part | Count |
| --- | ---: |
| Axial points | 960 |
| All two-heavy products with common label $16r$ for $4\le r\le15$ | 18,432 |
| Three additional pairs of heavy lines, all four signs on each | 12 |
| 2,450 four-root products other than double pairs | 39,200 |
| 5,052 three-block products on individual heavy lines | 40,416 |
| **Total** | **99,020** |

Number the short lines starting with zero, then 120 root lines and 1,080 heavy lines. Within each part use increasing byte order and the original lift order, taking representatives $v<-v$ lexicographically. The three extra pairs of lines are $(248,244)$, $(305,305)$ and $(308,308)$, in positions 0 and 1. They exclude the last three exceptional tuples in the search with the other fixed products.

For [the index list](anchors.txt), take the source triples, split each heavy factor into its lines in lift order and place all nonzero shifts before all zero shifts, preserving order within each part. There are 40,320 products followed by 3,840. Each index starts at zero and fixes all eight signs on its three lines. We found the list by covering unwanted tuples with blocking products, releasing batches of products and covering the newly exposed tuples again.

## Finite reduction

Consider any candidate outside the fixed set. Its four blocks need only have **integer entries**. The fixed axial points bound its absolute product with each root in a block by 8. In particular any two coordinate magnitudes sum to at most 4. If the largest is 4 or 3 the squared block norm is at most 16. For magnitudes at most 2, the roots with eight entries of magnitude 1 give an additional bound. If a coordinate vanishes, signs can match on all nonzero entries, so the sum of magnitudes is at most 8. Otherwise a matching sign choice may require changing one smallest coordinate. If all magnitudes equal 2 even that change gives product 12. In the remaining case the sum is at most 10, allowing at most two entries of magnitude 2. Thus the squared block norm is always at most 16.

Independent block sign changes preserve every fixed product. We enumerate one representative of each opposite pair and zero, leaving 73,937 octuples. For each octuple we tabulate its maximum scalar product with every alphabet used in a fixed product. Maxima add across blocks because signs and lifts occur independently.

The C++ search orders the four squared norms as $x\ge y\ge z\ge w$ with sum 32. We have $8\le x\le16$, $y\ge6$ and $z\le10$. It places the largest block first in a temporarily rotated tuple, tries all placements of the other norms and restores all rotations. Equal norms still allow independent block choices. With four equal norms one placement already enumerates every ordered tuple.

* For any two blocks, test all 12 complete two-heavy alphabets. The three omitted labels never participate in this filter.
* For each surviving pair of largest blocks, intersect the masks for possible third and fourth blocks. A fixed three-block product with zero at the fourth position and a root at the third bounds the support on that root by 16 minus the known contributions. Use the same test with the two positions exchanged.
* Join the two lists, test their mutual pair constraint and all fixed four-root words. The driver deduplicates tuples and checks the remaining constraints against all 5,052 triples and the three extra two-heavy products.

The last step leaves 65,204 tuples before assigning block signs. Direct lookup identifies every surviving block with a short line of the source alphabet. This conclusion is obtained by enumeration. It is the step that extends the [earlier completion argument](../../verifications/improved/dim32-e8-split-triangles/optimality.md) from four copies of doubled E8 to the whole integer shell.

| Remaining form | Tuples |
| --- | ---: |
| Two heavy blocks in the three omitted labels | 1,150 |
| One heavy block and two roots | 59,766 |
| Two pairs of equal root labels | 4,251 |
| Three copies of one root label and a partner | 37 |

## Counting individual points

The following bounds count the fixed points in their respective layers as well.

**Two heavy blocks.** For a fixed position pair and a fixed first vector, the second vectors have pairwise products at most zero. There are at most 16 such nonzero vectors in eight dimensions. Indeed their unit Gram matrix $G$ of size $m$ satisfies $\operatorname{tr}(G^2)\le 2m$ by $t^2\le-t$ on $[-1,0]$ and $\sum_{ij}G_{ij}\ge0$. The rank is at least $m^2/\operatorname{tr}(G^2)$. The first vector comes from 15 labels of 16 lifts each, giving at most $6\cdot240\cdot16=23,040$ points.

**Nonzero shift.** Every surviving triangle has the same nonzero low nibble $x$ on all three labels. Fix its heavy position and signed heavy lift. Each of the three other positions has 16 possible signed roots over $x$. A specific signed root in one position admits at most two completions, since the common blocks contribute 24 and the remaining roots must be opposite in the same position. Each point uses two root incidences. This gives at most 48 points per heavy lift and $4\cdot15\cdot7\cdot16\cdot48=322,560$ in the layer.

**Zero shift and additional four-root points.** The verifier checks that zero-shift triangles have equal root labels. Apply the joint counting argument from [the split-triangle proof](../../verifications/improved/dim32-e8-split-triangles/optimality.md#a-joint-bound-of-46080). The following details specify its hypotheses and the charge used here.

For a repeated root label $a$ with low nibble $x$, orient each of the eight heavy lines of label $x$ by a representative $p$ with $p\cdot a=4$. An index consists of $a,p$ and four signs. A copy of $a$ uses its sign relative to the chosen root representative. A partner uses its projection sign on $p$. Each partner has exactly two nonzero projections, both of magnitude 8. With positive projection its product with $a$ is 0 or 4, always 0 in a double pair. Any two such partners orthogonal to $a$ have product at least 4. The driver checks these facts on all surviving partners.

* A zero-shift triangle puts an arrow from its heavy position to its empty position. Its heavy sign is measured relative to $p$. Assign half a unit at each value of the unused sign. There is at most one outgoing arrow per position at an index because distinct targets would give common contributions $16+8$.
* A double pair marks the edge between partner positions. Assign a quarter unit for each choice of repeated label and each of the two partner projections. At most one point marks an edge, since the common roots contribute 16 and both partner products are positive. Neither direction of the edge can carry an arrow.
* A triple with one partner marks the partner position as a singleton and contributes half a unit at each nonzero projection. The three common roots permit at most one singleton per position. An outgoing or incoming arrow there would give at least $16+8$ or $16+4$, respectively. With two or more singletons all their partners must be orthogonal to $a$, since two common roots already give 16. Then no marked edge can meet a singleton, by the positive product between the partners.

The verifier enumerates all $4^4$ arrow patterns and all subsets of isolated vertices. The maximum charge is three units per index. Every point distributes one unit in total, so the joint bound is $120\cdot8\cdot16\cdot3=46,080$.

Finally the axial points and the 2,450 fixed four-root products bring the total to

$$
960+23,040+39,200+322,560+46,080=431,840.
$$
