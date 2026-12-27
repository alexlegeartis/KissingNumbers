# What complete D4 shells can do in dimensions 44–48

The [45D construction](../../verifications/improved/dim45-three-new-shells/) reaches 7,668,879 by moving individual directions. This note explains an obstruction to doing that job with common scalar heights alone. It also gives bounds on specific whole-shell searches in the four nearby dimensions. **Every bound here is conditional on the model below.** None is an upper bound on the unrestricted kissing number.

Run `python3 -B check.py` here with NumPy and assertions enabled. [check.py](check.py) uses the [D4 moment forms](../../verifications/improved/dim44-d4-section/families.npz) and the [45D family indices](../../verifications/improved/dim45-three-new-shells/families.json). It does not need the large body enumerations.

| Dimension | Assumptions in addition to the model | Result |
|---|---|---:|
| 44 | P48n, some radius-72 shell | Maximum 4,940,961 |
| 45 | P48m, the nine shells in any one of three specified lists | Infeasible |
| 46 | P48m, class 121 at radius 72 and the six specified radius-68 shells | At most 13,387,797 |
| 47 | P48m, class 0 at radius 72 and the twelve specified radius-68 shells | Maximum 23,766,960 |
| 48 | P48m, class 0 at radius 72 | Maximum 52,416,000 |

## Model

Use the rank-44 body metric and classes in the [D4 section](../../verifications/improved/dim44-d4-section/) and the [P48m section](../../verifications/improved/dim45-p48m-partial-section/). We inherit the calibration counts (0,0,0,134) for P48n and (0,20,20,148) for P48m, the minimum six and the affine population identities. The class number is its zero-based index in the sorted list of normal labels modulo 324.

A shell contains every body of a chosen class and squared length r, with a common real vector h in k extra coordinates. Here k is the dimension minus 44. Write N = r + ‖h‖². Require N ≤ 72 and normalize each vector separately. Repeating a shell at another head is allowed. Unit vectors entirely in the head space are allowed as well.

Use the sufficient class-distance test for two shells of radii r and s at heads h and g,

    r + s − d + 2 h·g ≤ √(NM),     M = s + ‖g‖².

The difference distance d is 72 minus twelve times the least squared length of a normal representative, increased by 24 if the first shell is empty. The enumeration of profiles in [−4,4]⁴ suffices since the minimum normal length squared is at most 3 and each normal has squared length 6. The code checks the integral normal costs. For distinct bodies in a single class d = 72. For repeated copies of the same shell use d = 0 to include identical bodies.

For a fixed body repeated m times, the sum of its normalized copies has squared length at least m²r/72 by projection along the body. The angle condition gives at most m(m+1)/2. Hence m(2r−72) ≤ 72. At r = 36 the heads must instead have pairwise nonpositive products. There can be at most 2k of them. Indeed, after normalizing these heads their Gram matrix has trace m and sum of squares at most 2m, since off-diagonal entries satisfy t² ≤ −t and all entries sum to a nonnegative number. Rank at most k gives the result. A zero head at this radius precludes any repetition.

For pure heads a rough bound is 3ᵏ, by disjoint open balls of radius 1/2 inside a ball of radius 3/2. In two head dimensions the sharper bound is six by arc length. With a radius-72 core in class c, every other shell must have r ≤ d(c,i). Equality forces N = 72.

## 44D and 45D

For each of the 33 possible 44D cores, all compatible shells with r ≥ 60 fit together. Omitting any of these loses more than the total size of every smaller compatible shell. Keeping them leaves a mutually compatible list. Maximizing over the cores gives 4,940,961. The [17 additional directions](../../verifications/improved/dim43-45-wider-exchanges/) are outside this model.

In 45D take the five common family indices 30, 47, 41, 25, 26 in the new JSON file, and any one row below.

| Families of radii 60, 56, 56 | New shell of radius 52 |
|---|---|
| 5, 23, 49 | 56 |
| 39, 29, 24 | 57 |
| 16, 15, 27 | 58 |

The core has zero height. The radius-68 heights have magnitude two and must be opposite, so a reflection fixes their signs. Cover every other allowed height interval by closed intervals of length 1/16, rounding outwards. For two heights the left side of the test minus its right side is concave in each argument separately. Its minimum over a rectangle occurs at a corner. For each interval of one family test the four corners against the hull of the surviving intervals of another family. If all fail, delete the interval. Each list eventually loses a full domain. This covers real heights, including interval boundaries. The 45D construction moves the bodies of families 5, 16 and 39 to escape these obstructions.

## 46D

Require the radius-68 classes 81, 100, 139, 210, 250 and 268. Their heads have length two. The pairwise bounds are exactly the Gram entries of a regular hexagon. The sum of the head vectors has nonnegative squared length and the sum of these Gram bounds is zero, so every bound must be tight. Choose coordinates (x,√3 y) as in `RING`. All later arguments use these two coordinates.

For a candidate shell of squared radius r, start with an upper bound Q = 72−r on the squared head length. Against each fixed head g of full squared norm M = 72 we have

    2 h·g ≤ √(72(r+Q)) − r − s + d.

Intersect these half-planes, rounding the radical up to a multiple of 1/100000. The hexagon makes the polygon bounded. The maximum squared head length on it occurs at a vertex. Intersect all line pairs by rational arithmetic and use this maximum to tighten Q. If it is below the lower bound (r+72−d(c,i))²/72−r from the core, exclude the shell. Inconclusive cases stay in the count. One copy of every remaining shell would give at most **13,387,794** points. A shell forced to the maximum norm of its polygon must use a maximizing vertex by strict convexity. This pins the two further six-element sets `SECOND` and `THIRD` whenever included.

To bound repetitions, two possible heads h and g of the same shell must satisfy

    ‖h‖² + ‖g‖² − 4 h·g ≥ 2r

by the arithmetic-geometric mean inequality. The routine `single` covers the heads by closed rectangles and discards a rectangle only when a norm or angular inequality fails throughout. It bounds the left side above on surviving rectangles by evaluating corners, using separate convexity. If this test is inconclusive the count uses the general multiplicity bound. The three resulting upper allowances for extra copies are 56,830 with the hexagon, 120 after adding `SECOND`, and zero after adding both sets. Omitting even one member of the next set loses more than the current allowance plus six.

Finally, omitting any of the radius-44 classes 313, 47 and 203 costs more than six. When present, their forced heads have squared length 28 and pairwise product −14. Against each such head a unit pure direction must have product at most √18. Each forbidden arc about one of these three equidistant directions has half-width greater than 30 degrees. Each remaining gap has width less than 60 degrees, allowing at most three pure directions in total.

## 47D and 48D

Here the core has class zero. The radius-68 shells in increasing class order correspond to the 24 rows of `ROOTS`. In 47D require the twelve with last coordinate zero. In 48D, the rough multiplicity bounds on all eligible shells give at most 52,505,096 body points. Omitting any radius-68 shell loses more than the excess over 52,416,000 plus 81 pure heads. Thus it suffices to study all 24.

Represent the heads by t/√2. The required heads are twice the listed roots in t coordinates, up to orthogonal equivalence. The Gram bounds sum to zero as in 46D. In 47D none of the other twelve radius-68 classes can be added. Against the selected antipodal pairs its products are fixed in both directions. These products reproduce the projection of the omitted root onto the first three coordinates, which has too small a norm.

The core forces full norm for every eligible shell. With a fixed list of heads v the candidate t must therefore satisfy

    t·v ≤ 72−r−s+d,      ‖t‖² = 2(72−r).

Enumerate the vertices of this bounded polytope by every nonsingular subsystem. The checker uses exact determinants and verifies each scaled inverse by integer multiplication. If no vertex exceeds the target squared norm, only vertices attaining it can lie on the sphere. In 48D this settles every shell. In 47D eight radius-44 classes remain undecided at first. The six available radius-64 shells have unique heads. Dropping even one costs more than four copies of every undecided shell plus 27 pure heads. Include all six and repeat the vertex test. It now settles the eight classes. All resulting candidate shells pass the pairwise tests simultaneously.

The body totals are **23,766,954** and **52,415,976**. Omitting any radius-44 copy costs more than the volume bound on pure heads. Their t vectors run over the signed permutations of (6,4,2) and (6,4,2,0), respectively. A pure unit vector with absolute entries sorted as a ≥ b ≥ c ≥ … must satisfy 6a+4b+2c ≤ 6. The sorted nonnegative cone is generated by initial strings of ones followed by zeros. On each generator the linear form is at least six times the Euclidean norm. Equality holds only on a single coordinate or on four equal entries, and any nontrivial mixture gives strict inequality by the triangle inequality. This leaves the six signed axes in dimension three, and eight signed axes plus sixteen half-sign vectors in dimension four. The checker verifies all these pure heads against one another and the body shells.
