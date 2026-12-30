# A conditional maximum in 37 dimensions

Keep the main 131,072 words and the 1,559 full octads indexed by [fixed.txt](fixed.txt) in [supports.txt](supports.txt), starting at zero. This fixes 330,624 points. Allow any disjoint collection of the following additions, all at squared norm 32.

* A group of 4,096 words has arbitrary signs on any common 24 of the first 32 sites, zero elsewhere in the body and a common real tail of squared norm 8. Groups can choose different codes, supports and tails.
* Single signed octad points, roots and stars have the magnitudes in the [construction](README.md). Arbitrary subsets of signings are allowed.

**The maximum is 602,192.** Thus 271,568 points can be removed simultaneously before optimizing. The finite checks are reproduced by the [commands here](README.md#optional-conditional-maximum). The bound does not cover replacing groups with a collection of unrelated dense points.

## Groups and projections

At a fixed tail the body distance is at least eight. Puncture any one coordinate. The disjoint radius-three balls in length 23 have size $1+23+253+1771=2048$, so 4,096 words partition the cube by these balls. The original code has covering radius at most four.

Projection on any seven or fewer sites is uniform, even for nonlinear codes. Puncture outside those sites. For a character supported on $k$ sites the sum over the radius-three ball at zero is
$$
\sum_{j=0}^3\sum_{i=0}^j(-1)^i\binom{k}{i}\binom{23-k}{j-i}.
$$
[bound.py](bound.py) checks this is nonzero for $1\le k\le7$. The sum over the cube is zero, so the sum over centres is zero. Fourier inversion gives uniformity.

For a fixed full octad $S$ with nonempty tail part $J$, a group on body support $P$ with tail $t$ must satisfy
$$
\sum_{i\in J}|t_i|\le c_J,\qquad c_J=\min_{S:\,\mathrm{tail}(S)=J}(8-|S\cap P|).
$$
Choose tail signs to agree, complete the octad to even parity, then match the at most seven common body signs in the group. Against an individual sparse point replace the absolute sum by the actual signed sum and double the centre weight for a star.

To avoid the main code a body needs distance at least four from every projected main word. [project.cpp](project.cpp) tries all 10,518,300 omissions of eight sites. Puncturing quotients the syndrome space by the omitted columns. A syndrome missing from sums of up to three remaining columns exists for only 88 omissions. For 84 of these, the fixed octads bound all five magnitudes by one, too small for the norm. The remaining omissions are the four bytes in the [table of frames](README.md#construction).

For each byte all magnitudes are at most two. Every pair has sum of magnitudes at most two except pairs within the listed parts of the frame. In byte 2 the parts are $D=\{0,3,4\}$ and $\{1,2\}$. In the three ordinary bytes the parts are two pairs and one singleton.

On an ordinary byte the largest magnitude $x$ exceeds one. Aside from one possible partner the other three magnitudes are at most $2-x$. Thus $8\le2x^2+3(2-x)^2$ forces $x=2$ and a partner of magnitude two. There are exactly eight possible signed tails, each with capacity 4,096 by the puncturing bound.

On byte 2 any two groups have nonpositive tail product by covering radius four. For their normalized tail Gram matrix $G$,
$$
m^2/5\le\operatorname{tr}(G^2)\le2m.
$$
Use the rank for the first inequality and $g_{ij}^2\le-g_{ij}$ off the diagonal together with the nonnegative squared norm of the sum for the second. Hence $m\le10$. Equality requires off-diagonal entries 0 or $-1$ and zero sum, giving five orthogonal antipodal pairs. In total at most 34 groups fit.

A separate check in `omissions` yields the same four possible bytes without the main code if all 2,570 full octads are fixed. [scan.cpp](scan.cpp) leaves 80 omissions where some magnitude could exceed one. The singleton bounds there are at most two. A single large magnitude forces a permutation of $(2,1,1,1,1)$, ruled out by a tight subset containing it. Exactly two large magnitudes must sum to more than three, since otherwise their squares sum to less than five. Three large magnitudes have sum above three and pair sums above two. Testing these necessary conditions leaves only the four bytes.

## Additional octad points

A support meeting a fixed full octad in at least five places is unusable. Match signs on the intersection and adjust parity outside it. On an identical support an odd signing conflicts with an even one at distance one. On any free support flipping a chosen sign pairs off the 256 signings, so at most 128 can be used.

[scan.cpp](scan.cpp) tests all 38,608,020 supports by indexing their five-subsets. Only the 1,011 released supports and 137 others remain. Allow the full 128 on every released support.

With all 24 ordinary groups present, 23 of the 137 further supports survive. A failed absolute-value test against a pair rules out every signing because all four signs of the pair occur. The 23 supports meet only $D$ in the tail. Their individual budget $8-|S\cap P|$ against the byte-2 groups is as follows.

| Tail sites | Budget | Supports |
|---:|---:|---:|
| 1 | 1 | 2 |
| 2 | 2 | 15 |
| 3 | 3 | 2 |
| 3 | 4 | 4 |

Suppose the ten groups on byte 2 are present. Their frame must split across $D$ and its complement. If a largest magnitude is in the complement, the ordinary quadratic bound gives a pure pair on the complement. Otherwise $8\le3x^2+2(2-x)^2$ implies $x\ge8/5$. Such a vector contributes at most $8/25$ in squared projection to the complement. Five orthogonal representatives must contribute 16 there, requiring two pure directions. The three others lie on $D$.

For a sign vector on one or two of the three sites, the sum of squared products against the three frame representatives on $D$ is 8 or 16. The budgets would give at most 3 or 12 respectively. Only six supports remain.

Each representative on $D$ has squared norm eight and magnitudes at most two, hence absolute sum at least four. Equality requires two twos and a zero. Two orthogonal equality rows would occupy the same plane, forcing a third row of magnitude $\sqrt8$ on one site. Thus at least two rows have absolute sum greater than four and no zero entry. By orthogonality their signs differ even up to overall reversal. Each forbids a different antipodal pair of triples, leaving at most four signed triples.

The six supports partition into cliques of sizes 1, 2 and 3 under intersection of size five. Each support has a private body coordinate within its clique. Fix one tail signing and sample all 32 body signs uniformly. For each support, the event of matching a chosen word on its four nonprivate body coordinates has probability equal to its number of chosen words divided by 16. The private coordinate has at most one completion. These events are disjoint within each clique, since otherwise two chosen points agree on their five common coordinates. The added count is at most $3\cdot4\cdot16=192$.

**Equality forces the special frame.** If all three absolute sums exceeded four, at most two signed triples would remain, giving at most 96 points. Thus some representative is $(2,2,0)$ up to signs and permutation on $D$. The others have form $(x,-x,z)$. Their last coordinates have squared sum eight, so both have $|z|=2$, giving $|x|=\sqrt2$. Orthogonality now gives exactly the lines $a,b_+,b_-$ in the construction. This does not imply uniqueness of the body codes or octads.

## Stars and deleted roots

Each star point forbids one signed root for each of its four centre–leaf pairs. For a given signed pair with a specified centre at most four star points are possible. Dividing coordinates by two, the common contribution is five against a cutoff of four. The remaining vectors have squared norm three and products at most $-1$, giving $0\le3m-m(m-1)$ by summing.

A full octad containing the centre and three leaves rules out a star by agreement on those signs. The routine `stars` in [bound.py](bound.py) checks all $37\binom{36}4$ placements. The fixed octads leave 89, the ordinary groups leave 71, with all possible signs included in the latter test.

**Complete stars.** For sets of 16 using even leaf parity, two stars with a common centre cannot share a leaf. Net gain is four times the number of reciprocal centre–leaf pairs. Of 90 possible reciprocal pairs, at most ten coexist by the exact clique search in `bound.py`. This gives 40.

**Arbitrary individual signings.** For a signed root not containing axis 34 the total number of stars it forbids is at most four even with both orientations. For pairs occurring in both directions the checker maximizes this number by explicit clique search. Only positive signs need testing since the relaxed candidate list contains every signing.

Fix one sign on axis 34. Write $O$ for chosen stars with centre 34 and that sign, $I$ for those with leaf 34 and that sign, and $L$ for the number of forbidden signed roots using 34 and that sign. Write $Z$ for all stars not using 34. At least $Z+3\sum I/4$ roots outside 34 are lost, summing over the two signs. Net gain is thus at most $\sum(4O+I-4L)/4$.

[stars_exact.py](stars_exact.py) builds a binary model for one sign with 736 outgoing and 320 incoming candidates, and 64 root indicators. It excludes every conflicting pair, charges each forbidden root and bounds each orientation per signed pair by four. A separate clique calculation in `bound.py` limits the incoming count from centres 5, 6, 16, 21 together to 16. Ten other centres supply at most eight each, giving $I\le96$.

CP-SAT reports **INFEASIBLE** for $4O+I-4L\ge81$. The same bound applies to each sign, giving net gain at most 40. This step relies on rerunning the solver. Without it $O\le L$ and $I\le96$ give an upper bound of 48 for arbitrary signed stars.

## Dropping groups

Even without the ordinary groups, 89 star placements admit at most $89\cdot16$ points by flipping one leaf sign. Each lost root can pay for at most eight incidences, each star requires four. Net gain is at most 712.

A missing ordinary direction can expose at most 27 additional supports by `extra_bounds`. Charge a signing to a missing direction whose inequality it violates. Reversing all tail signs shows at most half the tail signings violate that inequality. Pairing body signs by flipping one coordinate halves the count again. This allows at most $27\cdot64$ points per missing ordinary group. If byte 2 has fewer than ten groups, allow all $23\cdot128$ points on the other supports.

Both $27\cdot64+712$ and $23\cdot128+712$ are less than 4,096. Losing a group cannot pay. The simultaneous maximum is
$$
131072+34\cdot4096+2570\cdot128+192+2664+40=602192.
$$

## Single insertions without grouping

Keep the entire exhibited configuration. An additional word of 32 body signs is excluded by covering radius six of the main code. An individual 24-sign word with arbitrary tail of squared norm eight has one of the 88 omissions. For a whole byte, covering radius four on that support and the opposite tails force orthogonality to the frame. At most one axis remains. A different frame meets the candidate in 16 body sites with projected radius two and has a tail entry of magnitude two on that axis, bounding the missing component by two.

All other omissions split as $(4,4,0,0)$ across the bytes up to permutation. Two families meet the candidate on 20 sites with projected radius three, bounding each absolute tail product in their frames by two. Each frame then bounds the squared projection onto its span by $5\cdot2^2/8$. The two coordinate spans cover all five sites, so the squared norm is at most five. These support counts and projected radii are checked by `saturation`.
