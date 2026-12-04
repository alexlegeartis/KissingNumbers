# A continuous cap bound for Takhanov's 26-dimensional kernel

The result applies to the 26-dimensional witness at Takhanov's [v0.2 commit](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2). Fix its 200,864 exterior points, the 20 signed axes, and all 224 signed four-support points. Permit all other points to move anywhere on the unit sphere of the ten-dimensional kernel, with arbitrary real coordinates.

1. Such a configuration has at most **201,236 points**, 24 more than the published witness.
2. Starting at the published witness, a strict gain in this family requires deleting **at least four** of the 104 published rational points. Adding points with zero, one, two, or three deletions is exhaustively excluded. The existence of a gain with four deletions is open in this calculation.

## The cap cover

Use the orthogonal frame in the published file `d26_blocks.json`, normalized so a kernel point has coordinates $x$ with unit Euclidean norm. Write $a_i=|x_i|$. The signed axes imply $a_i\le1/2$. Each signed tetrad on a support $S$ implies $\sum_{i\in S}a_i\le 1$. For the exterior, scale its 2,601 distinct frame projections as in the upstream certificate. For each of the additional unsigned inequalities entered in the verifier, it checks that *every* signing of its nonzero coefficients occurs among those projections.

Take the relaxation formed by the coordinate bounds, nonnegativity, and the 26 inequalities in `WALLS`. Exact polytope clipping gives 1,880 vertices. Of these, 1,856 have norm strictly below one, 20 are half the indicator vector of a four-subset of a published five-coordinate support, and four are half the indicator vectors of the four full five-coordinate supports.

For any admissible unit magnitude vector $a$, the maximum of $a\cdot v$ over those vertices is at least $a\cdot a=1$. A vertex of norm below one cannot achieve that value. Any of the 20 four-support vertices is coordinatewise bounded by a full five-support vertex. Thus for some published support $S$ we have $\sum_{i\in S}a_i\ge2$. With the corresponding signs on $S$, the unit vector $c$ with coefficients $\pm 1/\sqrt5$ there satisfies $x\cdot c\ge2/\sqrt5$. Each such cap has radius at most $\arccos(2/\sqrt5)<30^\circ$. A 60-degree code contains at most one point in each cap. The 4 supports and 32 signs give $200864+244+128=201236$.

## Exchanges of at most three rows

The 26 published template points occupy 26 distinct labels on each support. This follows directly from their signs and from $\sum_j |u_j|\ge 2\sum_j u_j^2=2$. For any candidate in another signed cap, write $y_j$ for its five main magnitudes. They obey $0\le y_j\le1/2$ and $\sum_j y_j\ge2$. Scale them down until the sum is two. A stock row $u$ assigns signed coefficients $b_j=s_ju_j$ in this cap. At sum two, the minimum dot product against this row equals $(\sum_j b_j-\max_j b_j)/2$. Indeed, $1-2y_j$ are nonnegative and sum to one. If this lower bound exceeds $1/2$, the stock row must be deleted, including before scaling. Transverse coordinates do not affect that dot product.

The six empty labels in lexicographic sign order have the following compulsory deletions, using the zero-based stock indices.

| Empty label | Required deletions |
|---|---|
| ----+ | 3, 11 |
| --+++ | 0, 1, 9 |
| -+-+- | 2, 4, 5, 8, 20 |
| +--++ | 12, 19, 21 |
| +++-- | 6, 18, 22, 24 |
| +++-+ | 7, 15, 23, 25 |

The six sets are disjoint, so up to three deletions open at most one empty label across the entire kernel. A gain then requires filling all released labels as well as that vacancy. Deletions in other chambers do not relax any constraint used in the test. The verifier examines the compulsory pair, that pair supplemented by each of the 24 possible other deletions, and the two compulsory triples. This gives four cases at size two and 104 at size three over all four chambers.

For each required label, intersect the positive orthant relaxation with its five-coordinate sum bound and its signed inequalities against the retained stock template on that support. All these cuts are exact. For any admissible unit point $a$ in this region there is a vertex $v$ satisfying $a\cdot v\ge1$, so $\|a-v\|\le\sqrt{\|v\|^2-1}$. These vertices and radii cover every allowed point, including points outside the original five-coordinate subspace. Given two cover vertices, maximize the distance of their centers over transverse signs by using opposite signs on every borrowed axis. Add the two covering radii to this center distance. Whenever that upper bound is less than one, the two vertices cannot witness mutually compatible unit points. The resulting graph has no selection of one mutually compatible cover vertex from every required label in any tested case. The verifier rounds every square root upwards by at most $10^{-6}$ before excluding a pair.

## Reproduction

Run `python verify_kernel26.py /path/to/77f0860/version2/certificates` with Python 3.10+ and NumPy. The script verifies the two source-data hashes, rebuilds the projected exterior, and uses integer arithmetic after the NumPy extraction. Clipping computes all new vertices at intersections of the cutting plane with old edges. Two distinct old vertices are adjacent exactly when no third vertex belongs to the intersection of their common supporting faces.
