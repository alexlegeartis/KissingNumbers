# The price of replacing the pole layer in 26D–31D

**26 December 2026.** In each of the [six local configurations](../../verifications/improved/dim25-31-leech-recombinations/) and in each of Takhanov's six pinned inputs, replacing the whole pole layer has net gain at most zero. This also allows deletion of any number of other points. The new poles may have arbitrary real coordinates. The result leaves open simultaneous insertion of new points outside the pole subspace.

Use squared norm 128 with product bound 64. Write k = d − 24. A pole lies entirely in the last k coordinates. An auxiliary fibre consists of all points sharing a given tail of squared norm 64. In units of 4 for the last coordinates a pole p has squared norm 8, a fibre tail t has squared norm 4 and their product must be at most 4. Every original pole has two entries ±2 and the rest zero. Let n(t) be the number of points in the fibre.

The data below use the local coordinates. Large fibres have n(t) ≥ k. The original 30D and 31D inputs have different fibre counts, handled by the same checker.

| d | Poles | Large fibres | Small fibres | Upper bound on net gain |
|---:|---:|---:|---:|---:|
| 26 | 4 | 4 | 0 | 0 |
| 27 | 12 | 6 | 0 | 0 |
| 28 | 24 | 24 | 0 | 0 |
| 29 | 40 | 74 | 0 | 0 |
| 30 | 60 | 140 | 0 | 0 |
| 31 | 84 | 312 | 30 | 0 |

## Replay

[check.py](check.py) uses Python 3.10 or later and NumPy. Run from the repository root. The optional second command reads d26.npz through d31.npz from the directory of original input files and verifies their SHA-256 digests against [claims.json](../../verifications/improved/dim25-31-leech-recombinations/claims.json). The [source links](../../verifications/improved/dim25-31-leech-recombinations/README.md) identify these files.

```sh
python -B research/26-31-pole-layer-20261226/check.py
python -B research/26-31-pole-layer-20261226/check.py --originals /path/to/inputs
```

## Large fibres

Suppose a new pole has p·t > 4. The whole old fibre at t must disappear. There can be at most k such new poles for the same t. Indeed, their projections on the unit vector t/2 are strictly greater than 2. Removing those components leaves vectors with strictly negative pairwise products in dimension k−1. There are at most k of these. Otherwise an affine dependence splits into two positive linear combinations with disjoint supports that are equal, and the squared norm of that common vector would be negative.

Assign each pole violating a large fibre to one such fibre. This accounts for at most one pole per deleted auxiliary point. It remains to count poles respecting all large fibres. In 27D the classical [three-dimensional kissing number](../../upper_bounds/cohn_20261226.json) already bounds the entire pole set by 12.

## Remaining real directions

All signed axes are large. In each orthant let x be the coordinatewise absolute value of p. Start with the cube [0,2]ᵏ. For every large tail of weight four agreeing with the orthant signs on its support, intersect with the half-space where the sum on that support is at most 4. Omitting other inequalities at this stage only enlarges the polytope.

The cuts are exact. A vertex is kept with the bit set of its tight inequalities. The common tight inequalities of two distinct vertices describe their smallest common face. If precisely two vertices lie on it, it is an edge. A cut retains the old vertices in the closed half-space and creates a new vertex at every crossing edge. Coordinates are integers with a final positive common denominator, reduced by the greatest common divisor. Every intermediate polytope is full dimensional since a sufficiently small positive constant vector satisfies all inequalities strictly.

Except for the local 30D case below, every vertex has squared norm at most 8. Strict convexity of squared norm forces a feasible pole to be a vertex of squared norm exactly 8. After restoring signs and checking the remaining large inequalities, only the old poles survive in 26D, 28D, 29D and the original 30D input.

### Small fibres in 31D

The local input leaves 124 boundary vectors. Takhanov's input has 308 large and 34 small fibres and leaves 140 boundary vectors. For each small fibre individually, at most n(t) of the surviving vectors violate it. Each pole violating any small fibre can therefore be assigned to a deleted auxiliary point just as before. In each input only four extra directions remain. The checker pairs them with four distinct old poles with which they conflict. Any new pole set containing one of these extra directions must omit its partner, so this last exchange cannot increase the count either.

### A continuous region in the local 30D case

All signs occur on each of the eight supports of size four. With indices starting at zero, split the orthant polytope at x₀ + x₂ + x₃ = 4. The lower part has 72 vertices and the upper part has 26, including the boundary in each case. In the lower part, every vertex of squared norm at least 8 is an old pole.

Write S = {0,2,3}. For nonnegative x and y put

```text
G(x,y) = sum over S of xᵢ yᵢ − sum outside S of xᵢ yᵢ.
```

For all ordered pairs of upper vertices the checker verifies 2G(x,y) ≥ x·x, with strict inequality whenever the sum of x on S exceeds 4. This extends to the entire upper part by linearity in y and convexity of x·x in x. A strict point needs at least one strict vertex in its convex combination.

Consequently, two poles with sum of absolute values on S greater than 4 cannot agree in sign on S. Their product would be at least G(x,y) > 4. All three of these coordinates are nonzero. Each such pole excludes the three old poles supported on pairs from S with the same signs, since the remaining coordinate is at most 2. Each excluded old pole belongs to just two such sign patterns. Thus the number of excluded old poles is at least three halves the number of new poles in this region.

The original 30D input has 156 large fibres and needs no extra cut. For 25D see the [circle replacement check](../25d-circle-replacements-20261226/).
