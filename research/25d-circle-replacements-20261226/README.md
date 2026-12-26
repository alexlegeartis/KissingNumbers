# Testing every pair of equatorial sites in 25D

**26 December 2026.** The 197,600-point count stands. The obstruction below applies even after moving all 3,438 off-equator points independently by a small amount. It concerns a specific way to split one or two Leech sites. It gives no upper bound for the unrestricted kissing number.

## Statement

Use squared norm 32 and maximum product 16. The [25D data](../../verifications/improved/dim25-31-leech-recombinations/) give the 194,162 equatorial Leech sites of S. Ma's configuration before deformation and the 3,438 remaining directions. Normalize the latter to length √32 and call them anchors. Allow each anchor to move anywhere on the sphere within Euclidean distance 1/32 of its original location. This distance is 1/(32√32) on the unit sphere.

Write e for the last coordinate vector. Consider either of the following proposals.

* Choose any equatorial site u. Place two new points within distance 1/32 of the meridian semicircle u cos θ + √32 e sin θ with |θ| ≤ π/2.
* Choose any two different equatorial sites u and v. Let m = (u+v)/2, w = (u−v)/2 and r = w·w. Place three new points within distance 1/32 of the circle m + w cos θ + √r e sin θ.

All the new points have squared norm 32. Each may use a different angle and a different displacement. Both proposals are impossible, even if every other equatorial site is removed. Only the products of new points with anchors and with one another are needed. Consequently, executing several of these operations together cannot help under the same anchor hypothesis.

| Tested family | Number tested | Remaining |
|---|---:|---:|
| Single sites | 194,162 | 0 |
| Pair with product 16 | 441,342,387 | 0 |
| Pair with product 8 | 4,517,191,072 | 0 |
| Pair with product 0 | 8,932,190,940 | 0 |
| Pair with product −8 | 4,517,192,509 | 0 |
| Pair with product −16 | 441,330,585 | 0 |
| Pair with product −32 | 96,548 | 0 |
| **All unordered pairs** | **18,849,344,041** | **0** |

For product 16 one can discard a pair immediately. Among three unit directions on a circle some two have product at least −1/2. With r = 8 this gives product at least 24 − 4 = 20 before displacement. Moving both points can reduce the product by at most 2√32/32.

## Replay

Run from the repository root with Python, NumPy and g++ with AVX2 and OpenMP. The full pass stores about 1.34 GB of endpoint products. It takes several minutes on a multicore host. The last command is a quick sample.

```sh
dir=research/25d-circle-replacements-20261226
python -B "$dir/check.py" --workers 48
python -B "$dir/check.py" --only radial --workers 4
python -B "$dir/check.py" --sample 128 --workers 4
```

[check.py](check.py) checks the source digest through the existing decoder. It rounds each anchor coordinate to the nearest multiple of 1/512 by integer square comparisons. The error in the whole vector is at most 5/1024. The Python check bounds every stored endpoint product in units of 1/512 between −16,500 and 8,300. Binary32 is exact for this preliminary range check since every sum of absolute products is less than 6 × 2,900. The largest possible product difference fits in a signed 16-bit word. The two angular coefficients in [check.cpp](check.cpp) are bounded by 32,767. The packed multiply-adds fit in signed 32 bits, since 32,767 × (24,800 + 2,900) is below that limit. The squared screening comparisons use 64-bit arithmetic. Skipping a blocker can only leave extra candidates.

## The meridians

[radial.cpp](radial.cpp) covers each sign of the angle using t = tan(|θ|/2) from 1/4 to 1 in steps of 1/32. The sine and cosine are 2t/(1+t²) and (1−t²)/(1+t²). In every interval the checker finds a rounded anchor whose product is greater than 16.5 at both ends. The last coordinate contributes nonnegatively, so replacing √32 by 181/32 is a lower bound. Between the endpoints the same product stays above 16.5, since a positive superlevel set of a sinusoid is an arc and the interval has length less than π.

The combined rounding and movement error is below 0.5. Both new points would therefore lie near the central arc with t < 1/4. Their distance is at most 2√32 × 8/17 + 2/32, strictly less than the required √32.

## The circles

The code uses two polygonal meshes in the plane of the circle. An integer pair (a,b) represents the vector (a, b/(2√r)) divided by a scale L. The scale is 4,096 for r = 12 and 2,048 otherwise. Trigonometry proposes vertices. Integer inequalities certify their norms in [0.999, 1.001], positive consecutive determinants, and lower bounds of 0.995100 and 0.999916 on consecutive normalized products for 64 and 512 vertices respectively. Thus the closed sequence travels counterclockwise around the circle at least once. By the half-angle formula each unit direction is within chord distance η = 0.05 or 0.0065 of a normalized mesh direction. Including the radial error of the mesh adds at most 0.001.

Let x be a new point and y an anchor after the permitted movements. For the associated mesh point g in the original coordinates and the rounded anchor z,

```text
|g·z − x·y| ≤ √32 (√r (η + 0.001) + 1/16) + 30/1024.
```

Here |g| < 6. The generator verifies that the chosen product cutoff is strictly above 16 plus this error. A cell can be removed as soon as the product of its mesh point with one rounded anchor exceeds the cutoff. With p and q the two stored endpoint products and h the stored anchor height, the numerator over 1,024 L is L(p+q) + a(p−q) + bh.

Two undisplaced circle points must be at distance at least √32 − 2/32. Their unit directions in the circle plane therefore have product at most 1 − 16/r + √32/(16r). Passing to normalized mesh directions adds at most 2η. The generator checks that all smaller index separations than those in the table have strictly larger normalized product than this bound, using integer squares with the signs checked separately.

| r | Minimum gap, 64 cells | Minimum gap, 512 cells |
|---:|---:|---:|
| 12 | 19 | 153 |
| 16 | 15 | 126 |
| 20 | 13 | 109 |
| 24 | 12 | 98 |
| 32 | 10 | 82 |

For each possible first cell, the earliest two allowed successors leave the largest possible gap back to the first. The coarse pass skips a range of starts only when even the earliest third cell is too late for all of them. The fine pass recomputes blockers and tries every surviving start. This is a covering argument for continuous angles.

A different set of anchors, larger changes to them, or placements away from these circles remain open. See also the [separate pole calculation](../26-31-pole-layer-20261226/).
