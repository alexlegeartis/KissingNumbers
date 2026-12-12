# Which frame improvements transfer from 25D–31D to 32D–48D?

**12 December 2026.** The 16-coordinate projection is a bottleneck starting in 32D. Even allowing every other coordinate to change, keeping those projections costs at least 80,239 points in 32D. In 40D the exact maximum under this restriction is **531,120**, against an unrestricted construction with **1,140,183** points.

The earlier dimensions have a different obstruction. We determined the exact maxima of three elementary operations. The 27D construction below gains one full frame over our [previous independent design](../25-31-quaternary-frames-20261212/). It gives **209,864** with its auxiliary layers, up 106 on that design and 244 short of Takhanov. In the native 32D signed construction we found a noncongruent tie at **352,992** and proved two local exclusions. No unrestricted record changes.

## Reproduce the results

From this directory, use Python 3, NumPy and g++ with C++17 and OpenMP. The first command checks the full [receipt](verification.json). The others run separate checks or export the points with binary64 verification. The graph searches are exhaustive and can take several minutes. All inputs are in the repository.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B check.py --workers 8
python -B check.py --only proof --workers 8
python -B check.py --only signs --workers 8
python -B check.py --only table
python -B check.py --precision 64 --workers 8 --export /tmp/frame-limits
```

All exported archives use the key `points` and signed integer coordinates of squared norm 128. Divide each entry by √128 for unit vectors. Products must be at most 64. The all-pairs code checks norms, checks opposite rows before using antipodal symmetry, and handles the two nonantipodal outputs separately. With at most 48 coordinates bounded by 16 the integer sums are exact even in binary32. [witnesses.py](witnesses.py) and the [earlier checker](../../verifications/improved/dim28-31-quaternary-frames/verify.py) contain the geometry tests.

## The projection bound

Split the doubled Leech shell into an octad I and its 16-coordinate complement J as in the [quaternary construction](../../verifications/improved/dim28-31-quaternary-frames/). Let P be the set of all distinct projections onto J. In dimension d consider any configuration of squared norm 128 whose projection onto a fixed 16-dimensional subspace belongs to P, up to a common orthogonal identification. The remaining m = d − 16 coordinates can be arbitrary real vectors. No antipodality, dependence on the original lifts or equal counts per fibre are assumed.

| Squared length of projection | Distinct projections | Maximum points per projection |
|---:|---:|---:|
| 128 | 4,320 | 1 |
| 96 | 61,440 | 2 |
| 64 | 4,320 | 2m |
| 0 | 1 | K(m) |

Here K(m) is the unrestricted kissing number in m dimensions. [check.py](check.py) recomputes the first two columns from the Golay code. Two rows with equal projection of squared length q have residual product at most 64 − q. At q = 96 the two residuals must be opposite. At q = 64 normalize the residuals to unit length. Their Gram matrix G has off-diagonal entries in [−1,0]. For n such rows, the sum of those entries is at least −n, since the total sum is the squared length of the vector sum. Thus tr(G²) ≤ 2n. Cauchy–Schwarz on the nonzero eigenvalues gives n² ≤ m tr(G²), hence n ≤ 2m.

It follows that the number of points with projection in P is at most

```text
127,200 + 8,640 m + K(m).
```

This applies to a subset of any construction. Each point beyond the bound needs a projection outside P. Many points could share a new projection. The argument does not count how many new projection values are required. The reverse, mixed and cap operations can leave P, so this test does not exclude using them to build other configurations.

### When the bound is sharp

The direct version below keeps the original 240 rows at projection zero. The other three length classes attain their separate upper bounds in all three examples.

| Dimension | Direct | After filling the zero projection | Upper bound with projections in P | Best unrestricted construction |
|---:|---:|---:|---:|---:|
| 32 | 265,680 | 269,760 | 272,753 | 352,992 |
| 40 | 334,800 | **531,120** | **531,120** | 1,140,183 |
| 48 | 403,920 | 756,672 | 3,560,742 | 52,416,000 |

In 32D we use all four choices of z for each nonzero x in the earlier GF(4) rule. Assign the eight tail roots with first label x to those four pairs. For each of the 15 remaining frames (0,y), choose two bijective assignments y ↦ j and y ↦ k on the nonzero elements of GF(4)² satisfying Tr(j·y) = 1, k·y = 1 and k outside {ωj, ω²j}. Pair roots with first label k by addition of the frame label and use the eight tail roots with first label j. The builder finds the bijections by backtracking. Each of the 135 frames now carries four replacements. In 40D and 48D each additional eight-coordinate block supplies a copy of the old 69,120-point grid, reusing J.

For projection zero, use the pure 16-coordinate shell in 32D and a whole Leech shell on three disjoint octads in 40D. Since K(24) = 196,560, the 40D construction attains the upper bound. In 48D we transplant the [native 32D signed configuration](../../verifications/improved/dim32-35-signed-layers/nonantipodal32/). Two full octads occupy the first two blocks and swapping two pairs of coordinates makes the last two blocks compatible with the extra copies. All three unions pass complete pair checks.

## Where each dimension stands

These are the best lower bounds in the [12 December Cohn snapshot](../../common/cohn_20261212.json) and this repository through commit `44b6670`, with Cohn’s upper bounds. The projected column uses the bound above with Cohn’s upper bound in dimension m. The final column is a **minimum number of points outside P** for a strict improvement. A zero means the bound supplies no obstruction. Every unrestricted optimum in this table remains unresolved in the sources checked.

| d | Best lower | Upper | Projected upper | Outside P needed |
|---:|---:|---:|---:|---:|
| 25 | 197,595 | 264,296 | 205,323 | 0 |
| 26 | 201,236 | 366,121 | 214,152 | 0 |
| 27 | 210,108 | 519,809 | 223,107 | 0 |
| 28 | 224,656 | 749,409 | 232,234 | 0 |
| 29 | 232,515 | 1,073,065 | 241,583 | 0 |
| 30 | 249,336 | 1,535,145 | 251,332 | 0 |
| 31 | 251,942 | 2,211,182 | 261,651 | 0 |
| 32 | 352,992 | 3,157,062 | 272,753 | 80,240 |
| 33 | 370,590 | 4,488,275 | 285,034 | 85,557 |
| 34 | 391,010 | 6,415,039 | 299,095 | 91,916 |
| 35 | 415,384 | 9,129,495 | 315,732 | 99,653 |
| 36 | 506,646 | 12,987,549 | 336,128 | 170,519 |
| 37 | 544,666 | 18,498,316 | 362,063 | 182,604 |
| 38 | 662,556 | 26,346,940 | 397,918 | 264,639 |
| 39 | 834,460 | 37,826,766 | 448,012 | 386,449 |
| 40 | 1,140,183 | 53,589,200 | 531,120 | 609,064 |
| 41 | 1,460,066 | 76,287,040 | 607,496 | 852,571 |
| 42 | 1,991,475 | 108,404,055 | 717,961 | 1,273,515 |
| 43 | 2,921,383 | 153,813,582 | 880,289 | 2,041,095 |
| 44 | 4,940,961 | 220,788,272 | 1,118,529 | 3,822,433 |
| 45 | 7,655,929 | 316,735,249 | 1,450,825 | 6,205,105 |
| 46 | 13,387,797 | 441,900,184 | 1,921,545 | 11,466,253 |
| 47 | 23,766,960 | 621,658,419 | 2,606,222 | 21,160,739 |
| 48 | 52,416,000 | 867,897,072 | 3,560,742 | 48,855,259 |

The repository is ahead of this snapshot in 28–31D, 35D, 43D and 45D. The [25D–27D research families](../25-27-centres-and-frames-20261212/) tie Takhanov. For 29D and 30D the [earlier frame exchanges](../../verifications/improved/dim29-30-frame-exchanges/) are 123 and 36 above his counts. For 28D and 31D see the [quaternary designs](../../verifications/improved/dim28-31-quaternary-frames/). The 47D and 48D lower bounds here come from the external table.

## The exact limits in 25D–27D

A frame consists of eight perpendicular octad axes and sixteen perpendicular complementary axes. At squared norm 128, each axis has squared norm 64. Use both signs of every axis. There are 135 frames. A *whole-frame* operation means making the same choice for all 32 signed complementary vectors b in the frame.

| Dimension | Permitted operation | Exact maximum | Points gained per operation |
|---:|---|---:|---:|
| 25 | Rotate one octad axis onto the common new line | 10 | 64 |
| 26 | Replace two axes using one fixed orthogonal pair of tail lines | 34 | 128 |
| 27 | Choose one of three coordinate planes, using its two diagonal lines | 99 | 128 |

The maxima concern the operation counts. Each frame can be used at most once. We still have to price other layers, and partial frames, unrelated rotations and other vectors remain open. The proof uses [planes.py](planes.py) and [cliques.cpp](cliques.cpp). The latter recursively colours the compatibility graph. A clique takes at most one vertex of each colour, so vertices whose remaining prefix has too few colours can be skipped.

### The rotation in 25D

For each chosen octad axis p, replace (±p,b,0) by (±p/√2,b,±4√2) with independent signs. The product test between two chosen lines reduces to |p·q| ≤ 16 with distinct frame labels. The code checks this reduction against the product tables. Any eleven lines in eight dimensions contain a nonorthogonal pair. Root reflections act transitively on the 1,080 lines, and the reflections fixing one act transitively on its allowed nonorthogonal partners. We check the permutations and both transitivity claims directly. The reflections fixing the pair leave 14 cases for a third line. None admits eight further lines. The [existing ten-axis witness](../25-31-quaternary-frames-20261212/data/design25.npz) attains the limit. With two poles it gives 197,202.

### Ordered pairs in 26D

For two axes u, v of the same frame use roots (u+v)/2 and (u−v)/2. Give the first root one tail line and the second the other. The tails have squared length 32. For each b, take both signs of the root and of its designated tail independently. This earns four net points per b.

Use the earlier GF(4) labels, with quadratic form Q(x,y) = Tr(x·y) and binary polar form B. Write addition of labels as +. Each option has frame f, first root a, second root b′ = a+f, with Q(f) = 0, f nonzero, Q(a) = 1 and B(f,a) = 0. The checker enumerates all 56 orders per frame and checks the axis identities. For distinct frames f,g, the largest absolute product on complementary axes is 32 when B(f,g) = 0 and 16 otherwise. Two root lines have absolute product 32 for equal labels and 16 times the polar form for unequal labels. These identities are checked from the actual coordinates.

Thus two options in one plane conflict if their frames agree, if they repeat either root in the same position, or if B(f,g) = 0 and either same-position root pair has polar form 1. This gives a graph on 7,560 options with no requirement that choices be grouped in eights.

**Why four initial vertices suffice.** A totally singular four-space contains 15 nonzero labels. For instance take x = 0. By [Witt’s extension lemma, Theorem 3.4](https://doi.org/10.7146/math.scand.a-120488), isometries of subspaces extend in this space with nonsingular polar form. In particular the 135 nonzero singular labels are transitive. A random isometric copy of that four-space meets any 33 chosen frames in 33 × 15 / 135 > 3 labels on average. Some four selected frames therefore have all mutual polar products zero.

**Why the reduction covers every choice.** Within such a seed of compatible options, the f vectors are mutually orthogonal for B, as are the a vectors and the b′ vectors. Expanding B(a+f,c+g) = 0 shows that B(f,c) = B(a,g). The lower triangle of these cross products, the known Q values and the full set of linear dependencies of the ordered f and a vectors determine the isometry of the span. Witt’s lemma extends it. The program retains one representative per signature up to permutation, extending the seeds one vertex at a time. There are 3 pair, 11 triple and 35 quadruple representatives.

**Enumeration.** For every seed, enumerate all 29-cliques in its common neighbourhood. For every resulting 33, intersect the original neighbourhoods again. The extension list is nonempty and contains no compatible pair. Every 33 extends to a 34 and no 35 exists. The search visits 794,304 seeded sets of size 33 and outputs 28,224 seeded sets of size 34, suppressing repeated extensions of the same 34 for a fixed seed. These counts include repetitions between seeds. The 26D witness in the replay uses the 34 operations alone, giving 200,912 before auxiliary points.

### Three planes in 27D

Use the lines (4,±4,0), (4,0,±4) and (0,4,±4). Distinct planes have absolute cross products 16. In particular, two different planes cannot use the same frame, or share a root line on frames with polar product zero.

Every 34 found above has two distinguished frame labels s,t, each having polar product 1 with 32 selected frames. The program checks that its full frame set is

```text
F(s,t) = {s,t} ∪ {f singular with B(f,s) = B(f,t) = 1},   B(s,t) = 0.
```

The other 32 ordered options form a single orbit up to isometry. To verify this, use nonsingular reflections to carry each of the 4,725 unordered pairs to {1,2}. Enumerate all 73,728 linear isometries preserving that unordered pair by adjoining images of the basis vectors, requiring independence, the correct Q value and all prior polar products. One orbit of size 128 contains every normalized choice of the 32 ordered options. Transporting back therefore covers the choices for every pair.

Take any two planes with at least 33 operations each. Extend each independently to a 34, then normalize the first pair to {1,2} and its 32 other options to the orbit representative. Each plane can omit at most one option. Their frame sets before omissions may therefore intersect in at most two frames. There are 72 candidate sets disjoint from F(1,2), 66 meeting it in one frame, and none meeting it in two. For each of the 128 choices on each set, allow the removal of any one of the first 32 options and count how many of the second 32 are still blocked. Only pairs {1,3} and {2,3} can survive with at most one omission on the second side.

If the first plane is full, either second pair must omit the label already used by the first plane and must use label 3. Thus there cannot be two 34s, nor a 34 and two 33s. A total of 100 would require one of these cases. Both (33,33,33) and (34,33,32) attain 99 in our replay.

### The cost of the 99th operation

The balanced witness has 196,560 + 99 × 128 + 12 = 209,244 points. **Every balanced choice of 33 operations per plane blocks all pure J contact midpoints.** The pair test above forces the three central pairs, up to isometry, to be {1,2}, {1,3} and {2,3}. Repeating a pair would force more than two common frames. Three omissions are needed just to resolve the three shared central labels. Thus the 96 other frame labels are fixed, and each plane keeps one central label. There are two ways to do this.

A further J midpoint would use two pure J vectors of squared norm 128 with product 64, and a real tail of squared norm 32. We test every one of the 302,400 midpoint lines. First compute each midpoint’s maximum absolute product with the axes of each of the 135 complementary frames. This gives 4,725 distinct rows of products, each occurring 64 times. The checker works directly in the original coordinates. It enumerates all 1,575 unordered triples {s,t,s+t} of nonzero orthogonal singular labels and both ways to assign the centres. Taking a maximum over the 33 frames per plane gives the same distribution of sorted products in all 3,150 cases.

| Products | Midpoint lines |
|---|---:|
| 32, 48, 64 | 3,456 |
| 32, 64, 64 | 9,216 |
| 48, 48, 48 | 18,432 |
| 48, 48, 64 | 172,800 |
| 64, 64, 64 | 98,496 |

A maximum of 64 forces both corresponding tail coordinates to vanish. A maximum of 48 forces the sum of their absolute values to be at most 4. In the first case a second plane bounds the last coordinate by 4, too. When all maxima equal 48, summing the three squared pair inequalities gives squared tail length at most 24. This blocks every such addition even after removing both endpoints, provided the balanced replacements stay fixed. This is a restriction on whole frames with the specified three tail planes.

Switching the three central assignments to the unbalanced choice in [design27.npz](design27.npz) preserves 99 operations. It opens room for 96 octad and 192 complementary lifts, 42 octad midpoints on 46 endpoint lines and 128 complementary midpoints on 128 endpoint lines. Each midpoint earns four points and each used endpoint line costs two. The result is **209,244 + 288 + 76 + 256 = 209,864**. This improvement over the independent trial still falls short of 210,108. The comparison explains why the search should include auxiliary costs in the objective even when the frame count is already maximal.

## A different 32D signing and two local limits

The [native 32D construction](../../verifications/improved/dim32-35-signed-layers/nonantipodal32/) has 131,072 dense points, 1,984 roots, 1,704 full supports with 128 even sign patterns each, and 1,824 exceptional signed points on 29 more supports. We kept the same supports and replaced **480** exceptional points. In the native scaling of squared norm 32, the squared length of the sum of all 352,992 vectors changes from **512 to 4,096**. This orthogonal invariant distinguishes the two configurations. [signs32.npz](signs32.npz) contains the replacement exceptional list, encoded by support and negative-coordinate masks. [signed_layer.py](signed_layer.py) verifies the new configuration in its entirety.

The search used the eight coordinates numbered 3, 7, …, 31 as a common set. Group the exceptional supports whose other coordinates belong to the same block of four. In six interacting groups, fix the signs common to each group outside the eight coordinates. Optimizing that slice alone gave an apparent 32-point gain after multiplication by the number of slices. Adjacent slices must use disjoint patterns on each support. Optimizing two slices together and choosing the slice by the parity of the common signs gave the new tie. The apparent gain did not survive. The stored list and proofs can be checked without the optimizer.

**Scope of the exclusions.** Allow arbitrary new signed octads, each with eight entries ±2 in native scaling. The other coordinates vanish. For both configurations, no gain is possible under either deletion budget below. These are simultaneous exchanges. The two budgets are separate.

| Allowed deletions | Budget | Supports after initial filtering | New points within budget, original | New points within budget, alternate |
|---|---:|---:|---:|---:|
| Exceptional points only | 24 | 171 | 41,588 | 41,536 |
| Any signed octads, including the full supports | 14 | 4,869 | 898,146 | 899,816 |

[exchanges.cpp](exchanges.cpp) enumerates all 10,518,300 weight-eight supports. For two signed octads with r common positions and k sign disagreements there, conflict means r − 2k > 4. Dense rows and roots always clear signed octads. A candidate meeting a full bank in 5, 6 or 7 coordinates conflicts with exactly 4, 2 or 8 even words there. On the bank itself only odd signs are new, and each conflicts with eight words. Thus the sum of these costs safely filters the supports before sign enumeration. The checker generates all 256 signs per surviving support and computes the exact list of old points blocking each new one.

For a compatible set A of new points, the least deletion cost is the size of the union D of their blocker lists. If any gain exists, choose an inclusion-minimal A with |A| > |D|. The incidence graph between A and D must be connected, since otherwise a component would give a smaller gain. No blocker can have degree one, since removing its sole neighbour takes away at least one unit of cost and loses only one point.

The search tries every possible first insertion in a fixed order. Until a gain is found, any blocker currently of degree one must acquire another neighbour. The program branches on all feasible ways to give it one. If there is no such blocker, connectivity requires the next insertion to touch an existing blocker. Branches exclude earlier alternatives at the same node so that no completion is lost. Every extension must remain compatible and respect the budget. The [receipt](verification.json) records the node counts. This argument leaves larger moves and changes of coordinate type open.

## Search priorities

* **25D–27D.** A larger rotation or a 35th uniform pair in one plane cannot work under the rules above. Price the gains from changing the centres and from partial frames together with the endpoint costs of the extra layers. The [earlier arbitrary-tail tests](../25-27-centres-and-frames-20261212/) also exclude isolated chord additions for the recorded 26D and 27D families.
* **28D–31D.** Keep the profitable quaternary assignments as a starting point. The gap between the projected and unrestricted bounds leaves room in these dimensions. In 29D and 30D the current winning constructions already use different exchanges.
* **32D–35D.** Search wider changes of supports and signs together. In 32D a gain using signed octads alone needs at least 15 deletions, or at least 25 if the 1,704 banks stay fixed.
* **36D–40D.** Use the dimension-specific Coxeter–Todd and binary-code constructions. A fixed J projection limits even the best completion in 40D to less than half the current count.
* **41D–48D.** The gap grows rapidly. The [construction guide](../../RESEARCH_GUIDE.md) covers the P48 sections and projections already used in 41D–46D. The last two dimensions use external benchmarks in the comparison above.
