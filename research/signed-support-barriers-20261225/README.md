# Limits on signed support exchanges in 32–40 dimensions

This study led to [685,644 points in 38D](../../verifications/improved/dim33-38-joint-sign-exchanges/), up four from 685,640. It also identifies which parts of the constructions a larger search must change.

## Scope

Keep the dense layers and the listed **anchors**, meaning all 128 signings of one parity on each specified eight-set. We allow arbitrary changes to the remaining signed octads, complete star banks and roots, subject to the restrictions below. A complete star bank has both centre signs and one parity class on four leaves for each centre sign. The two parities may differ.

| Dimension | Anchors | Candidate eight-sets | Additional octad cap | Total cap | Restriction on additional octads |
|---:|---:|---:|---:|---:|:---|
| 32 | 1,705 | 169 | 1,728 | 353,024 | At least 64 points on each occupied support |
| 33 | 1,819 | 77 | 1,536 | 375,804 | At least 64 |
| 34 | 1,981 | 52 | 832 | 404,280 | At least 64 |
| 35 | 2,137 | 0 | 0 | 456,344 | None |
| 36 | 2,383 | 107 | 576 | 537,496 | At least 64 |
| 37 | 2,570 | 234 | 576 | 594,440 | At least 64 |
| 38 | 2,770 | 145 | 512 | 685,644 | At least 64 |
| 39 | 3,142 | 715 | 42,624 | 840,980 | None |
| 40 | 3,785 | 1,260 | 69,120 | 1,212,400 | At most two occupied placements per boundary triple |

Each cap is conditional. No row bounds the unrestricted kissing number. The 32D control has some 32-point supports. Its count is the comparison here, without an assertion of attainment under the 64-point condition. In 39D only the number of dense points matters. In 40D a gain with these anchors requires three occupied placements sharing a boundary triple, so at least one must have **42 or fewer points**.

### Replay

In this directory run

```sh
g++ -std=c++17 -O3 -march=native -Wall -Wextra -pedantic verify.cpp -o /tmp/replay-signed
/tmp/replay-signed > /tmp/replay-signed.txt
diff -u expected.txt /tmp/replay-signed.txt
```

The checker is single-threaded and uses GCC with libstdc++. It uses integer arithmetic and needs no solver, archive or network connection. Its inputs are `inputs.txt`, `weights39.txt` and the 40D constants in `paired40.hpp`. The [lower-bound verifier](../../verifications/improved/dim33-38-joint-sign-exchanges/verify.py) separately checks the actual configurations in 33D, 34D and 38D.

## Common counting arguments

Divide the sparse coordinates by two. Squared norm is eight and the maximum allowed product is four. Octads have eight entries of magnitude one. A star has a centre of magnitude two and four leaves of magnitude one. A root has two entries of magnitude two. All masks start at bit zero.

* On one eight-set, adjacent sign vectors in the binary cube are forbidden. An independent set has at most 128 elements by matching along one axis. At equality it is a parity class, since equality in a connected regular bipartite graph forces the complement to be independent too. An anchor can match any signs on up to seven positions. It excludes every other support sharing at least five axes. The checker marks its 56 five-subsets by combinatorial rank and prunes every increasing eight-tuple containing a marked subset.
* At most 128 signed octads can contain any given five-set, even across different supports. Fix the five signs. The residual vectors have squared norm three and distinct products at most $-1$. Nonnegativity of the squared norm of their sum gives at most four vectors, for each of 32 sign choices.
* For 33–38D a dense pair layer has 24 variable unit entries and two fixed entries of magnitude two in the original units. If the absolute weighted sum of a sparse row on these entries exceeds eight, the pair layer can align the signs. There are at most seven occupied variable axes when a fixed entry occurs. The difference code on the 24 signs is self-dual with minimum weight eight, so projection onto any seven axes is surjective. A missing pattern would give a nonzero dual word on those axes. All four fixed sign choices occur, except in 33D where the signs at 0 and 32 are equal. We treat cancellation there separately. Other dense restrictions may be ignored when deriving a cap.
* A star cannot have its centre and at least three leaves in an anchor. For another octad containing the centre and exactly three leaves, a star can match those signs and set the unused sign by parity. With all four leaves in the octad this argument does not apply. The tests distinguish the two cases.
* Each star gives 16 points and forbids all four roots on each of its four centre-to-leaf edges. Two distinct banks with the same centre must have disjoint leaves. On equal leaves opposite parities give a distance-one conflict. On partially shared leaves both banks can align the shared signs. Thus a directed edge occurs at most once. The net contribution over the full root set is at most **four points per reciprocal pair** of stars, where each centre is a leaf of the other.
* For different centres, a reciprocal pair must have disjoint leaves. With one or two shared leaves the signs can agree everywhere they meet. With three, even one forced disagreement leaves product five. With only one centre-to-leaf incidence, three shared leaves are also impossible, as one bank has a free leaf. These facts justify the compatibility tests in `star_match`. A clique on reciprocal pairs allows a star to occur in several pairs.

All maximum-clique exclusions use the same principle. Greedily colour a compatibility graph with independent colour classes. A clique uses at most one vertex of each colour. Branch in reverse colour order, intersecting the remaining candidates with the neighbourhood of the chosen vertex. Each remaining prefix is bounded by its last colour.

## When each occupied support has at least 64 points

Call two distinct supports neighbours if they share $p\ge5$ axes. They cannot agree on all shared signs. Over each choice of shared signs the remaining $8-p$ signs give at most $2^{7-p}$ words, by the cube argument. Each support therefore projects onto at least half the shared patterns. The two projections must be complementary halves. Both supports have exactly 64 points and every nonempty fibre is a parity class. The case $p=7$ is impossible: even one difference on the seven signs is forbidden between neighbours, contrary to connectedness of the seven-cube.

**Triangle test.** In a triangle of neighbours each axis in their union belongs to at least two supports. To see this, suppose $B$ has an axis private to it in a triangle $A,B,C$. The sign set on $B$ is invariant under even flips in $B\setminus A$ and in $B\setminus C$. Since these sets intersect, the flips generate all even flips off the triple intersection $I$. The projection onto $A\cap B$ is consequently determined by the signs on $I$: an unused coordinate outside $A$ balances any parity change. The same holds for $B\cap C$, with the same allowed signs on $I$. But conditional on fixed signs on $I$ the three support densities must all be $1/4$. Indeed the two projected densities for each neighbouring pair sum to $1/2$, and averaging down to $I$ gives three such equations. A projection determined by $I$ would have conditional density zero or $1/2$, a contradiction.

### 32D

The eight axes $4i+3$ form a common set. The candidates are this set itself and eight groups, each using private coordinates in $\{4i,4i+1,4i+2\}$ and omitting $4i+3$. Each group is pairwise neighbouring. If the common set is used, the triangle test permits at most one support per group. Otherwise, the pair and triangle tests give group maxima $4,4,4,3,4,3,3,3$ in units of 64. A singleton group can give at most two units.

To reach 28 units every group must attain its maximum. For a neighbour across groups, the two projections are complementary halves. On their common axes there must exist a nonempty subset $T$ on which the parity has nonzero mean for both supports. This follows by expanding the nonconstant half-set indicator in the orthogonal basis of parity functions. For support $A$ and each neighbour $B$ in its own group, $T$ contains all or none of $A\setminus B$ by invariance under even flips. It cannot lie in $A\cap B\cap C$ for two other group members, by conditional uniformity in the triangle test. Also, two neighbours in a different group would make a triangle with private axes. `parity32.hpp` checks all maximum group choices and excludes every simultaneous choice by these necessary tests. No complete star bank survives the anchors.

### 33D and 34D

The two fixed signs in 33D are equal. On a support using both of these axes and five or six variable axes of the pair layer, their octad signs must be opposite. Call such a support split. At most 64 words fit, since each of the two possible fixed patterns leaves an independent set in a six-cube. At equality each of these sets is one parity class. The axes outside an overlap cannot contain one fixed and one variable axis, because flipping that pair breaks the relation. The checker allows both fixed axes outside the overlap when the other six are shared. Two split neighbours containing both fixed axes cannot have complementary projections.

`split33.hpp` counts one slot per occupied support and permits a second slot only on isolated nonsplit supports. It enumerates the selections reaching 24 and 13 units respectively, pruning by graph colouring and the triangle test. In 34D a separate star clique bound gives at most 45 reciprocal pairs. In 33D the unrestricted star census has only 27 possible unordered centre pairs, so losing one unit cannot improve the result. At 24 units, the 192 surviving selections give two lists of potentially compatible stars, both allowing at most 15 reciprocal pairs. When a star meets all four leaves and its centre, avoiding a conflict forces a constant parity on the leaves or on the leaves plus centre. Neither is possible on a split support at equality, since a nonempty proper subset of the six free axes has both parities. On other supports the parity must be invariant under the even flips off each overlap.

### 35–38D

In 35D enumeration leaves no additional support. In 36–38D the union of all remaining candidates has just 12 axes. In their four-set complements, a neighbouring pair must intersect in at most two axes. A triple of pairwise intersecting complements must have all three pairwise intersections equal by the triangle test. The checker excludes families of sizes 10, 10 and 9 respectively.

An isolated support can contribute more than 64, but then every other support contains its four-axis complement. Fixing signs on those four axes leaves vectors in eight dimensions with nonpositive pairwise products. There are at most 16 by the orthoplex bound. For a short proof, normalize to unit length. The sum of all off-diagonal Gram entries is at least $-n$, so the sum of squared entries is at most $2n$. The trace-rank inequality gives $n^2\le8(2n)$. Hence at most $128+16\cdot16=384$ octads are possible in the isolated case.

The star clique bounds are 51, 24 and 20 reciprocal pairs in 35D, 37D and 38D. The sole possible reciprocal pair in 36D reduces the candidates from 107 to 52. Repeating the triangle test there caps the residual layer at 512, a loss of at least 64 for four extra roots.

The twelve-axis reduction also applies without the 64-point condition. More than 577 residual octads in 36D or 37D would give at least 842 points in 12D, by adding the 264 roots on those axes.

## 39D with unrestricted residual signs

The 715 surviving supports split into six small groups with a common triple and a remainder of 665. The partition is only a convenience for the certificate. Take blocks of length eight, padding the last block with zero. Omit from the small groups the supports with sorted block sizes $(0,1,1,3,3)$. Among the others group by containment of a translate in one block of `0x0d` or `0x62`. The checker verifies disjointness. There are four groups of six supports and two of thirteen.

Fix the three signs on the common triple of a small group. Enumerate the 32 choices of the other five signs on each support. Compatibility requires product at most one on these five entries. `Core::verify` excludes a clique of size 25 in each graph of at most 416 vertices. One can reflect signs on individual axes to make one vector on the first occupied support all negative. This saves a factor of 32 without imposing symmetry on the family. The six groups together contribute at most $6\cdot8\cdot24=1,152$ points.

Each line of `weights39.txt` gives a five-set mask, its weight $w$, a number $k\le w$, then $k$ quadruples (centre, leaves, centre, leaves) specifying reciprocal pairs. The weights sum to 10,368. Every remaining support contains five-sets of total weight at least 32. The five-set argument bounds the remainder by $128\cdot10368/32=41,472$ points.

For each assigned pair the checker confirms that **every** remaining support containing the assigned five-set meets one of the stars at its centre and exactly three leaves. If the pair is present, that five-set is unused. Each realised assigned pair therefore deducts one unit of weight, losing at least $128/32=4$ points and covering the reciprocal credit. The condition $k\le w$ makes this valid for simultaneous assignments.

Of the 900 possible reciprocal pairs, 896 are assigned once. All four exceptions involve the star with centre 36 and leaves `0x80808080`. With that star present the group with core `0x0d` has only five available supports and its clique bound drops to 22 per choice of core signs. This saves the required 16. The total cap is therefore
$$
393216 + 3142\cdot128 + 1152 + 41472 + 4\binom{39}{2} = 840980.
$$

## 40D without requiring internal saturation

The [preceding study](../dim40-signed-octad-limits-20261225/) establishes a different result using fewer anchors and fixed stars, and also treats saturated internal triples. Here the stars, roots and all residual signs can move. We retain the 3,785 unpaired full supports of its control. `paired40.hpp` generates them from the same 44 seeds, removing the paired placements. Exact enumeration against those anchors leaves precisely the following 1,260 supports.

Use five cyclic rotations of the blocks. For one rotation leave block 4 empty and pair blocks 0 and 3, and blocks 1 and 2, label by label. There are eight sites of each type. A placement uses two sites of each type, hence eight original coordinates. In each of the 14 planes of four labels, the six **middle** placements use all four labels, and the twelve **outer** ones repeat one label. The actual orientations are specified in the code. A triple of sites covers six coordinates, so its total mass in units of 64 points is at most two by the five-set bound. A triple of three distinct labels is internal and belongs to one middle and one outer in the same plane. A boundary triple has two labels and belongs to three outers from different planes. Each label pair has four boundary triples.

**Half-integral reduction.** Suppose at most two placements of every boundary triple are occupied. On the occupied placements of one rotation let $z$ be the mass in units of 64. We only use $0\le z_i\le2$ and $z_i+z_j\le2$ for placements sharing a triple. These constraints have an integral maximizer of total mass. At an extreme point, any component of nonintegral entries joined by tight edges is bipartite, since an odd cycle would force every entry to one. A small alternating perturbation in either direction contradicts extremality. Thus we can prove a mass bound using $z_i\in\{0,1,2\}$. We extend by zero on omitted placements. Every triple still has total mass at most two.

**Plane bound.** In a plane let $E_t$ consist of outer placements of mass at least $t$, for $t=1,2$. Each outer touches two middle placements by internal triples. Write $V_t$ for all middle neighbours of $E_t$. The plane mass is at most
$$
12+\sum_{t=1}^2 (|E_t|-|V_t|).
$$
Drop nonpositive terms and let $c_i$ be the number of retained terms for plane $i$. Mark a label pair if the sum of the $c_i$ over its incident planes exceeds two.

For one retained term with outer set $E$, let $g=|E|-|V|$ and let $b$ count incidences of $E$ with boundary triples on marked pairs. If $s$ of the plane's six pairs are marked then
$$
8g-3b\le h(s),\qquad
h(s)=48-12s\ \ (s<6),\quad h(6)=-22.
$$
`local_bound` checks all $2^{12}$ subsets and $2^6$ choices of marks. Every marked pair supplies at most eight such incidences in total, since it has four triples of capacity two. For every one of the $3^{14}$ vectors $c$, `prices` verifies
$$
24\,\#\{\text{marked pairs}\}+\sum_i c_i h(s_i)\le384.
$$
This bounds the mass by $14\cdot12+384/8=216$ per rotation.

**Paying for stars.** Return to the actual, possibly fractional masses. In one rotation write $r,m$ for the outer and middle totals. The 336 internal triples give $2r+4m\le672$. There are 112 boundary triples, of which at least $r$ are used because each outer uses two and each has capacity two. If $\ell=216-r-m$ then at most $112-r\le16+2\ell$ are empty.

`star_bound` enumerates 1,440 candidate stars and 1,120 reciprocal pairs. For a star, use boundary triples whose six coordinates include its centre and three leaves with exactly two distinct labels on those four coordinates. The checker verifies that all three placements at each such triple are blocked. Charge the triple three units if the star has four potential partners, one otherwise. Each star receives at least three units per possible partner. Each triple has eight charging stars. Testing their 256 subsets, excluding incompatible pairs, gives a maximum of six units per triple. Hence six units per realised reciprocal pair can be paid by empty triples. With $L$ the sum of the five deficits, there are at most $80+2L$ reciprocal pairs. Since each lost mass unit costs 64 points, the net loss is at least $56L$. This gives
$$
655360+3785\cdot128+5\cdot216\cdot64+4(780+80)=1212400.
$$

## Inputs and attribution

[Henry Cohn’s table](https://cohn.mit.edu/kissing-numbers/) on 25 December 2026, rechecked after the earlier [snapshot](../../common/cohn_20261225.json), listed the totals in the table above except 685,640 in 38D. Those comparisons are dated. The arithmetic of the restricted caps is independent of the record list.

The 32D, 35–37D and 39D inputs are support masks extracted from [S. Ma’s published witnesses](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses). The 33D, 34D and 38D masks come from the [joint exchange certificates](../../verifications/improved/dim33-38-joint-sign-exchanges/). The 40D seeds and placements follow the [earlier reconstruction](../dim40-signed-octad-limits-20261225/). The files retain the original coordinate orders, with signs and duplicate support occurrences removed. For 32–39D `inputs.txt` gives the dimension, anchor count and dense pair count, then the masks of unit axes and fixed axes for each pair, then the anchor masks. Zero pair counts in 32D and 39D mean that no dense constraint is needed.

To check the extraction, put the pinned `d32.npz`, `d35.npz`, `d36.npz`, `d37.npz` and `d39.npz` in one directory, then run with Python 3.10+ and NumPy 2

```sh
python extract.py /path/to/witnesses > /tmp/extracted-supports.txt
diff -u inputs.txt /tmp/extracted-supports.txt
```

This optional replay checks the archive hashes, anchor parities and the 24-axis projection property used above. It does not independently verify every distance in the external configurations.

[Ma’s source notes](https://github.com/seanmamasde/llmcosolver/blob/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses/SOURCES.md) trace the signed layers to [Chance Kremer / Calistra Labs](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-lower-bounds/december-17/33-38), [Qihong Lin’s 32D supports](https://github.com/QH-Lin/kissing-number-32/tree/f367a9c5a051c0d6821ce71324b9dfa1ead76c2e) and [33–39D constructions](https://github.com/QH-Lin/kissing-numbers-33-39/tree/0c4e2bd486061b3fd55e128ac3497bfb12b73f07), [David Shan](https://doi.org/10.5281/zenodo.25465709), [P. Carder](https://doi.org/10.5281/zenodo.25144720) and [Brouwer’s tables](https://aeb.win.tue.nl/codes/Andw.html). Binary layers build on [Cheng and Sloane](https://doi.org/10.1137/0402003), [Edel, Rains and Sloane](https://doi.org/10.37236/1360), [Qiyuan Gu](https://doi.org/10.5281/zenodo.25225801), [H. Park](https://doi.org/10.5281/zenodo.25262139) and [Alexey Kravatskiy’s 39D construction](../../verifications/improved/dim39-binary-orthoplex-cosets-834460/). Lin and Park material carries [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the notices for [Lin 32D](Lin32-LICENSE.txt), [Shan](Shan-LICENSE.txt), [Lin 33–39D](../../verifications/improved/dim33-38-joint-sign-exchanges/Lin33-LICENSE.txt), [Calistra](../../verifications/improved/dim33-38-joint-sign-exchanges/Calistra-LICENSE.txt) and [Ma](../../verifications/improved/dim33-38-joint-sign-exchanges/Ma-LICENSE.txt).
