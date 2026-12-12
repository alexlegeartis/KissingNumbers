# Quaternary frames in dimensions 28 and 31

On 12 December 2026 the following two lower bounds passed complete pair verification. The inputs are a binary Golay code and two small arrays of construction choices. No earlier kissing configuration in dimension 25 or higher is required.

| Dimension | [Cohn snapshot](../../../common/cohn_20261212.json) | Previous repository result | New count | Gain over previous |
|---:|---:|---:|---:|---:|
| 28 | 223,528 | [223,528](../dim28-takhanov-root-exchange/) | **224,656** | **1,128** |
| 31 | 251,536 | [251,600](../dim31-mixed-heads/) | **251,942** | **342** |

The 28D count also exceeds [Takhanov's 223,496](../dim28-takhanov-root-exchange/) by 1,160. The [research log](../../../research/25-31-quaternary-frames-20261212/) gives results in all seven dimensions.

## Reproduce the results

Run from this directory with Python and NumPy. The first command builds both configurations, compares the results with the stored coordinates and checks every pair. The second repeats the same comparisons using binary64. The last two commands export the coordinates separately.

```sh
OPENBLAS_NUM_THREADS=1 python verify.py --workers 4
OPENBLAS_NUM_THREADS=1 python verify.py --workers 4 --precision 64
python construct.py 28 /tmp/coordinates28.npz
python construct.py 31 /tmp/coordinates31.npz
```

[Verification receipts](data/verification.json) include SHA-256 digests of the designs and concatenated coefficient arrays. [final.py](final.py) checks these digests and reports the counts for the registry.

## Read the coordinates

Both archives contain signed 8-bit integer coefficients ordered by the octad I, its complement J and the new coordinates T. Each array is sorted lexicographically. The second half of each is the negative of its first half in reverse order.

* [28D](data/coordinates28.npz) contains 224,656 integer rows in `points` and an empty `extra` array.
* [31D](data/coordinates31.npz) contains 250,150 rows in `points`. Multiply their last column by √2. In the 1,792 rows of `extra`, multiply columns 24 through 29 by √2 and column 30 by 2, using zero-based indices. Concatenate the two arrays.

All resulting rows have squared norm 128. Divide by √128 for unit vectors. For example, the following code decodes 31D for numerical use.

```python
import numpy as np
with np.load("data/coordinates31.npz") as data:
    x = data["points"].astype(float)
    y = data["extra"].astype(float)
x[:, -1] *= np.sqrt(2)
y[:, 24:30] *= np.sqrt(2)
y[:, 30] *= 2
unit_vectors = np.vstack([x, y]) / np.sqrt(128)
```

## From the Golay code to 135 frames

[construct.py](construct.py) doubles the [Leech shell](../../../common/leech.py) to squared norm 128 and splits its coordinates at the octad I = {0, 2, 4, 5, 6, 10, 11, 23}. The remaining 16 coordinates form J. The 69,120 points with squared block lengths (64, 64) break into 135 Cartesian products. Each has 16 signed octad vectors and 32 signed complementary vectors, or eight and sixteen perpendicular axes respectively.

The 120 lines of half-length pure octad roots have squared norm 32. The eight parities of their products with the basis in the builder, after dividing the products by 16, identify them with the nonsingular elements of a binary quadratic space. The same parity map on the octad axes identifies the 135 frames with the nonzero singular elements. We use a linear change of basis to express a label as (x,y) in GF(4)² × GF(4)² with quadratic form Tr(x·y). One byte stores x in its low four bits and y in its high four bits. Within a pair, the first coordinate occupies the low two bits. The field elements 0, 1, ω, ω² have codes 0, 1, 2, 3 and ω² = ω + 1.

Fix x ≠ 0. Exactly eight y satisfy Tr(x·y) = 0. Choose z with x·z = 1. For each of those eight frames f = (x,y), use the root labels

```text
c = (ωx, ω²y + z)
c + f = (ω²x, ωy + z).
```

Indeed x·y lies in {0,1}, so the two traces are Tr(x·y + ω) and Tr(x·y + ω²), both 1. The two labels determine orthogonal root lines. Thus one choice of x, z and two tail lines gives a replacement in eight different frames. The remaining 15 frames have x = 0 and are filled separately.

In the [28D design](data/design28.npz) and [31D design](data/design31.npz), each row of `families` gives x, z and two tail vectors. A row of `singles` gives f, c and two tail vectors. For every fixed complementary vector b in a frame, remove the four points (±u,b,0) and (±v,b,0) on the two affected axes. The two root lines have representatives (u+v)/2 and (u−v)/2 up to signs and order. Give each its designated tail t of squared norm 32. Both signs of the root and both signs of t are independent. This replaces four rows with eight for each of the 32 values of b, a net gain of 128 per frame replacement. The [earlier midpoint construction](../dim29-30-midpoint-replacements/source/) describes the elementary move.

## Completing the two constructions

In 28D the tails are D₄ root lines. In 31D use E₇ in the eight-coordinate representation with the last two entries opposite. Combining those entries into one multiplies the penultimate coordinate by √2. The 31D construction gives every frame three replacements, using six orthogonal tail lines. A seventh perpendicular direction is available locally. We found 28 distinct directions compatible with the rest of the design. Each carries 64 points of the `extra` array and displaces two poles.

In both designs `octad` and `complement` assign a frame to one more tail. The 31D complementary tails receive an additional factor of √2. The 28D `reverse` rows exchange the roles of the blocks, fixing an octad axis and splitting two complementary axes. Each `caps` row records two half-roots p and q and a tail t. Remove the signed endpoints 2p and 2q, counting each removed vector once across the whole array. Insert (±(p+q), ±t). Reusing endpoints is particularly effective in 28D, where 384 complementary choices use 192 endpoint lines. The 31D `mixed` rows have block norms squared (32,32,64) and independent signs on all three blocks. The `poles` rows supply the remaining pure tail points.

| Contribution | 28D | 31D |
|---|---:|---:|
| Leech shell | 196,560 | 196,560 |
| Grouped replacements | 24 × 8 × 128 | 45 × 8 × 128 |
| Individual frames | 8 × 128 | 45 × 128 |
| Octad and tail | 384 | 1,344 |
| Complement and tail | 768 | 1,792 |
| Reverse replacements, net | 72 | 0 |
| Octad caps, net | 128 − 32 | 0 |
| Complementary caps, net | 1,536 − 384 | 0 |
| Three-block additions | 0 | 336 |
| Pure tail points | 24 | 70 |
| **Total** | **224,656** | **251,942** |

## Exact geometry

The geometric check in [verify.py](verify.py) works directly on the two coefficient matrices. It checks bounds on the coefficients, confirms antipodes, verifies every squared norm, and uses the absolute product bound 64 on one representative per line. This also rejects duplicate or repeated opposite directions. Products of the two kinds of rows in 31D have the form a + b√2. The checker tests both signs by considering the signs of 64 − a and b before squaring. It never evaluates √2.

Coefficients are at most 16 in absolute value and the largest metric weight is four. Each sum of absolute products is bounded by 31 × 4 × 16². After checking norms, Cauchy–Schwarz bounds the magnitudes of a and b separately by 128, so all squared comparisons are also exact in binary32. The comparisons cover **25,235,046,840** and **31,737,259,711** unordered point pairs. The searches were heuristic. No optimality claim follows from them.
