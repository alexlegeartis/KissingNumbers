# Independent exchanges in four of Takhanov’s configurations

The point counts **tie Takhanov**. These constructions start from his published coordinates. None raises a kissing-number lower bound.

| Dimension | Points | Independent switches | Certified isometry classes, at least | Rows changed before switching | Rows controlled by switches |
|---:|---:|---:|---:|---:|---:|
| 26 | 201,236 | 44 | 2⁴⁴ | 0 | 316 |
| 27 | 210,108 | 35 | 2³⁵ | 222 | 936 |
| 29 | 232,392 | 182 | 2¹⁸² | 0 | 618 |
| 30 | 249,300 | 241 | 2²⁴¹ | 0 | 652 |

Every subset of switches works. Two different subsets give configurations that no orthogonal transformation can identify, even after relabeling points. The all-off member in 27D includes a fixed exchange of 222 points. In the other dimensions the all-off member is the original source.

A second search reduced the number of unordered pairs at exactly 60°. These four examples are **separate** from the switch families. Reducing contacts was a search objective. It does not by itself imply an additional point will fit.

| Dimension | Rows replaced | Original contacts | New contacts | Reduction |
|---:|---:|---:|---:|---:|
| 26 | 172 | 441,154,669 | 441,154,553 | 116 |
| 27 | 773 | 424,420,110 | 424,416,084 | 4,026 |
| 29 | 413 | 395,955,053 | 395,669,369 | 285,684 |
| 30 | 528 | 381,132,356 | 380,919,508 | 212,848 |

## Inputs and replay

Use [Takhanov’s version 0.3 certificates](https://github.com/k-nic/KissingNumbers/tree/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates) for 26D, 29D and 30D. Put `coordinates26_201236.npz`, `coordinates29_232392.npz` and `coordinates30_249300.npz` in one directory. The [27D archive](../dim27_discrete_20261121/data/d27_coordinates.npz) is already in this repository and comes from [version 0.1](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1/certificates). All scripts use the [pinned hashes](../26-30-midpoint-obstruction-20261212/verify.py). The files in [data](data/) contain only the exchanges.

From the repository root with Python and NumPy, the following verifies 27D against the pinned source and exports one choice. The mask is a nonnegative integer with bit zero controlling the first switch. The special mask `contacts` selects the separate contact-reduction example.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=research/26-30-switch-families-20261212
python -B "$dir/families.py" 27 --mask 0x25 --export /tmp/switch27.npz
python -B "$dir/families.py" 29 --data /path/to/inputs --mask contacts --export /tmp/contacts29.npz
```

The exported arrays use the source conventions. In 26D, normalize each row of `integer_rays` separately to length √128 before adjoining it to `fixed_integer`. Other dimensions have one `points` array of squared norm 128.

To reproduce the [full results](verification.json), use the commands below. The segment scans use a C++17 compiler and the earlier [interval checker](../26-30-midpoint-obstruction-20261212/boxes.cpp). The squared-norm-80 scan requires OpenMP and uses several GB of RAM. For CPU-only runs omit `--cuda`. The large Gram scans are substantially faster with CuPy on CUDA.

```sh
python -B "$dir/families.py" 26 27 29 30 --full --cuda --data /path/to/inputs
python -B "$dir/segments.py" 26 27 29 30 --cuda --data /path/to/inputs
python -B "$dir/noncontacts.py" 26 27 --cuda --data /path/to/inputs
python -B "$dir/midpoints80.py" 29 30 --workers 4 --data /path/to/inputs
```

## From local search to independent choices

We generated candidates from Leech contact midpoints, octad heads on a finer grid, and complementary heads obtained by subtracting half a pure Barnes–Wall vector from a mixed-frame head. For example, 4,147,200 incident pairs give 518,400 distinct complementary heads of squared norm 64. This recovers the 40 exceptional single complementary heads used in 29D. Each candidate paid for every source point it conflicted with. Multiple candidates could share a deletion.

Local search exchanged compatible sets, sometimes keeping a tie to explore another configuration. For two equal-size configurations, form the bipartite graph of conflicts between their exclusive rows. In a balanced connected component either side may replace the other. We collected these components, tested their cross-conflicts and selected disjoint compatible exchanges. To preserve the invariants below we also paired some 27D exchanges with their negatives and excluded some otherwise valid choices in 29D and 30D. The secondary search combined compatible exchanges using the exact change in contact count, including interactions between exchanges. We make no optimality claim for any menu or search objective.

In each `family*.npz`, `drop` indexes the source with the 26D general rays last. The same slice of `add` supplies replacements. Consecutive entries of `offsets` delimit the mandatory prefix and then one interval per bit. In `contacts*.npz` the whole exchange applies. [families.py](families.py) checks the source digest, norms, distinct choices and all pairs that can coexist with a new row. The `--full` option also checks every pair of original points. Integral products use exact integer arithmetic or binary32, whose absolute sum of products is bounded by 128. Products involving long integer rays are checked by integer inequalities before normalization.

## Distinguishing the configurations

It suffices to identify a spanning set of directions fixed individually by every possible isometry between two members. Then that isometry is the identity. Each switch has a genuinely new row, and compatibility prevents a row in one switch from reappearing in another.

* In 26D, choose pairs of permanent rays with a unique nonzero squared cosine among all pairs of source rays. If the norm product for one pair times that for another is not a square, their nonzero squared cosines cannot agree. This excludes every integral-integral and integral-ray pair as a competitor. Intersect two unique unordered pairs to identify a single direction.
* In 27D, the variable rows on each side of every switch are closed under negation. The set of points lacking an antipode is therefore invariant.
* In 29D and 30D, mark all points in pairs of inner product −80. An antipodal point cannot occur in such a pair because its opposite would have product 80. The checker verifies that all such pairs lie in the common part for every choice.

In the last three dimensions we color the marked set repeatedly by each point’s previous color and its multiset of products to each color class. A singleton color fixes that row. In all four dimensions a full-rank minor modulo 1009 proves spanning over the reals.

## Trying to add one more point

The following exclusions concern the switch families, with all chosen points kept. They impose no upper bound on the kissing number. They leave open changing the construction again or using projections outside the tested sets.

* In **26D and 27D**, no additional point can project onto **any segment between two minimal Leech vectors** in the first 24 coordinates.
* In **29D and 30D**, the same conclusion holds for **every contact segment**, whose endpoints have product 64. We also exclude all **midpoints** of pairs with product 32.

In each case the remaining coordinates are arbitrary real numbers subject to the norm. The proof covers all switch masks simultaneously.

### Contact segments

For distinct Leech vectors u and v with product 64, any interior point of their segment has product greater than 64 with both endpoints. Hence both endpoints must lie outside the common equator. There are 56,086,704 such candidate edges across the four dimensions, including edges whose endpoints may be restored by a switch.

For the half closer to u, average two existing points with opposite tails. If the resulting body m satisfies m·u > 64 and m·(u+v) ≥ 128, it excludes the entire half except possibly the midpoint, by linearity. The checker also tests each potentially omitted endpoint itself. A few tests require enumerating the choices of just the switches that have a row projecting past 64 at u. In 26D we additionally use sums of normalized rays. Scaling by 2²⁰ and truncating each coordinate introduces an error of less than √26 in length and thus less than 64 in a product with a candidate of length √128. The tests allow this error in the candidate’s favor.

At the midpoint the tail has squared length 32. [segments.py](segments.py) first applies the common integer rows using the earlier opposite-plane, rank and interval tests. For the remaining cases it covers the tail sphere with boxes. A box can be discarded if it misses the sphere, violates a mandatory inequality throughout, or rules out both alternatives of a switch. The two alternatives may be ruled out by different rows. Every inequality uses outward bounds, and a box surviving at the smallest scale fails the replay.

### Other segments in 26D and 27D

Write the projection as λu + (1−λ)v, with λ ≥ 1/2, and put D = u·v. [noncontacts.py](noncontacts.py) checks the shell products. The remaining cases have D in {−128, −64, −32, 0, 32}. The required squared tail length is q = 2λ(1−λ)(128−D). Write M for the largest absolute tail coordinate and k for the tail dimension.

The fixed tail poles force the sum of any two absolute tail coordinates to be at most 8. At each signed axial tail of length 8 there is a full 24-dimensional orthogonal frame with both signs. The frame bounds every body coordinate in that basis by 8−M. Consequently

```text
M² ≤ q ≤ M² + (k−1) min(M, 8−M)²
128−q ≤ 24 (8−M)².
```

The interval check first forces a collision if u is retained. For a deleted u we look for a lift whose body is (u+z)/2 for a shell point z, with both nonzero tail signs agreeing with the proposed tail. Its product with u is 96. Its product with v is at least (D−64)/2 unless z = −v, in which case D = −64 and the lower bound is −96. For D = −128 the product is also −96. The two selected tail coordinates have squared sum at least q−(k−2)M². Their absolute sum is at least their Euclidean norm and at least their squared sum divided by M when M is positive. Multiplying by 4 and adding the body bound proves a strict conflict throughout every surviving interval.

For 150 local 26D cases the checker instead uses the nearby general rays. It verifies q ≤ 41 and a lower bound on λ for each D, minimizes the projected product over all shell partners at that D, and bounds the tail loss by Cauchy–Schwarz. This closes the remaining cases without discretizing the proposed tail direction.

### Midpoints of pairs with product 32 in 29D and 30D

These midpoints have squared norm 80. The tail must have squared length 48. Both endpoints have product 80 with the proposed point and therefore must be absent. [midpoints80.py](midpoints80.py) found 127,874,361 candidate pairs in 29D and 275,355,048 in 30D. All are excluded by the common rows alone.

For a common body m with both tail signs ±4(eᵢ ± eⱼ), the two inequalities give

```text
|tᵢ ± tⱼ| ≤ (128 − m·u − m·v)/8.
```

The fixed poles supply the initial bound 8 on each sum and difference. The [sieve](sieve.cpp) intersects masks of products at least 64 and 48 to obtain bounds 0, 2 or 4. It tightens coordinate bounds using both signs and the triangle inequality. If the sum of the squared coordinate bounds is below 48 the pair is impossible. A second pass uses actual sums of products and rounds bounds upwards. The remaining 2,646 and 7,047 cases respectively go to the common-row interval test, compiled for squared tail length 48. It rejects every case. This argument does not test asymmetric positions on those segments.
