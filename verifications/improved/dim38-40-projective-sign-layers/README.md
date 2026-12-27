# More kissing points on the two projective lines

The new sign layers give **710,524 in 38D**, **951,700 in 39D** and
**1,355,696 in 40D**. The support code and the number of dense points
come from [the two-line construction](../dim38-40-two-projective-lines/).
In 38D we change the dense cosets. In 39D we rotate the last three
coordinates of the dense points. In 40D the dense points stay fixed.

| Dimension | Dense | Signed octads | Roots | Added on the lines | Total | Previous |
|---:|---:|---:|---:|---:|---:|---:|
| 38 | 262,144 | 445,056 | 2,812 | 512 | **710,524** | 710,012 |
| 39 | 393,216 | 554,496 | 2,964 | 1,024 | **951,700** | 950,676 |
| 40 | 655,360 | 693,120 | 3,120 | 4,096 | **1,355,696** | 1,351,600 |

Run `python verify.py` here in a repository checkout. The replay uses
Python 3.10+ and the standard library. It reads the preceding construction's
[generators](../dim38-40-two-projective-lines/dense.json) and uses its
[verifier](../dim38-40-two-projective-lines/verify.py) for the unchanged
parts. The earlier package gives the sources and licenses for those inputs.
All new parameters are in [verify.py](verify.py). The [counts](claims.json)
are constructive lower bounds. Optimality is open.

## Why an entire line is useful

Each old octad takes at most six coordinates from either projective line.
Assign the line labels to the axes specified in the verifier, in order.
Only the sparse construction is permuted. A new point has 18 or 19 nonzero
entries, all signed units on a single line. Against any signed octad its
product is at most six, exactly the allowed cutoff for squared norms
18 and 8. Against a root the product is at most four. The two lines are
orthogonal. Normalize every row separately.

To find compatible signs we projected each dense binary code onto candidate
subsets of one line. A parity check on that projection can force a sign
disagreement with an entire dense bank. We searched for several such checks
that could hold at once, then chose the sign code on each line. Bit zero
of a mask denotes axis zero and a set sign bit means a negative entry.

## 38D — three parity checks

Use the four square vertices with two tail entries of magnitude √2.
The new offsets are 0, 265229, 80172 and 341281. The binary distances
between banks are eight at adjacent vertices and six at opposite vertices.
Take three disjoint sets of 5, 6 and 7 coordinates on which all generators
and all offsets have even parity. Add axis 1 to obtain the 19-axis line.

Take the sign masks that are odd on each of the three sets and satisfy
seven further binary equations. Their columns are listed in `extra38`.
Enumeration gives 512 sign masks at pairwise distance at least five.
At least three signs disagree with every dense point, so the product
is at most 13, with 4 × 13² ≤ 19 × 40.

## A sign code for 39D and 40D

We use a quadratic representation of the Nordstrom–Robinson code on
16 positions and its translates. Label the positions by the bits
(a,b,c,e) of the integers 0 through 15, with a least significant.
For each label s from 0 to 7, let x run from 0 to 7. Let y be the XOR
of s and entry x of the list (0,1,3,6,7,4,5,2). Add all affine binary
functions to the polynomial

    x₀ab + x₁ac + x₂bc + y₀ce + y₁be + y₂ae.

The eight resulting classes each have 256 words. For the shortened classes
keep only words zero at positions 0 and 8 and delete these positions.
Each shortened class has 64 words. The replay generates these words directly
and tests every pair of new points within each line.

## 39D — two sevens and a rotation

In body units the 36 signs have magnitude one. Replace the three pairs of
opposite heads by ±2 times the rows of the following matrix divided by
113825, using the order in `check_rotation`.

    106200   -25728   -31871
     26800   110625        0
     30975    -7504   109272

The head Gram matrix is unchanged after accounting for the original scale
of six. The verifier checks the sum of the eight largest magnitudes for
octads and twice the sum of the largest two for roots.

Two disjoint seven-sets have even parity in every dense bank. The first
line consists of these sets, the first three unused body axes and all
three head axes. On the fourteen axes use the shortened classes with the
offsets in `extra39` to enforce odd parity on both sets. Append one signed
unit on a free body axis and three signed units on the head axes. Two
groups of eight classes contribute 2 × 8 × 64 points. For a dense row
the fourteen signs contribute at most ten, the free axis at most one.
The verifier bounds the remaining contribution by computing all head
products in integer numerators.

## 40D — eight labels on each line

The two tuples in `LINES40` partition the forty coordinates. On each
line place the full 16-bit class with label s on the first sixteen
positions, reversing signs 0 and 4. For s below four put signed units on
positions 16 and 17, otherwise on 18 and 19. The low two bits of s
give their signs. This gives 8 × 256 points on each line.

A new support meets each dense support in fourteen or sixteen axes.
The maximum permitted product is twelve. Project the dense generators
and the sign offset to the intersection. For fourteen common axes exclude
exact matches. For sixteen also exclude masks differing by one bit.
The verifier checks both projections for every dense bank and every
new sign mask.
