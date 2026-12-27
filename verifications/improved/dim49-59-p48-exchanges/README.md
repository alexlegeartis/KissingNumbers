# Exchanges of signed P48p heads in dimensions 49–59

On 27 December 2026 we improved eleven [previous certificates](../dim49-59-p48-reassignment/). The six new bounds in 51–56D also exceed [Joshua Smandych’s PR #6](https://github.com/alexlegeartis/KissingNumbers/pull/6) at [e78b9ff](https://github.com/alexlegeartis/KissingNumbers/commit/e78b9ff9f65e7d523a6d5a3ead8557ca010351ac). The PR first reported 52,744,738 in 53D and then raised it to 52,744,740. We compare with the latter. These are constructive lower bounds. No optimality or global priority claim is made.

| Dimension | Previous | PR #6 | New bound | Gain over previous | Gain over PR |
|---:|---:|---:|---:|---:|---:|
| 49 | 52,432,464 | — | **52,432,502** | +38 | — |
| 50 | 52,465,392 | — | **52,465,506** | +114 | — |
| 51 | 52,514,771 | 52,514,772 | **52,515,008** | +237 | +236 |
| 52 | 52,613,424 | 52,613,431 | **52,613,938** | +514 | +507 |
| 53 | 52,744,707 | 52,744,740 | **52,745,725** | +1,018 | +985 |
| 54 | 53,006,555 | 53,006,672 | **53,009,079** | +2,524 | +2,407 |
| 55 | 53,445,426 | 53,445,925 | **53,452,223** | +6,797 | +6,298 |
| 56 | 54,359,819 | 54,362,027 | **54,382,653** | +22,834 | +20,626 |
| 57 | 54,882,208 | — | **54,918,662** | +36,454 | — |
| 58 | 56,462,761 | — | **56,560,369** | +97,608 | — |
| 59 | 57,176,118 | — | **57,311,506** | +135,388 | — |

## Replay

Run from this directory with Python 3.10+ and NumPy. Keep the adjacent
[previous package](../dim49-59-p48-reassignment/) in place. The checks are offline.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py
OPENBLAS_NUM_THREADS=1 python3 -B test_verify.py
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --expanded
```

The first command verifies the certificate using the common class and exact conflict masks.
The second tests rejection of malformed indices, incompatible heads, incorrect transformations,
reserved heads and duplicate ownership. The last command checks all **128,980,101,272**
within-class pairs in their final 48-dimensional coordinates. Both modes reconstruct
all **15,826,734** assignments across the eleven configurations. Each compares full signed
48-tuples separately in each dimension and replays the tail geometry.

## What is stored

[certificate.npz](certificate.npz) contains a dictionary of 309,648 distinct integer rows
in `pool`. The first 16,500 rows form a class with every distinct raw product at most two.
The remaining rows are alternatives. For dimension d the fields beginning with `d_` give
one integral isometry per tail line in `T`, the class sizes in `sizes`, and the local
row indices in `gaps`. Split `gaps` at the cumulative sizes, then take the cumulative sum
of each piece, starting from zero. These are strictly increasing zero-based indices.
For line i multiply the selected rows on the right by `T[i]`.

The list already gives the final ownership. There is no tie-breaking step. For example,
50D uses three disjoint copies of the entire class. The six 51D classes have sizes
16,500, 16,500, 16,500, 16,500, 16,499 and 16,497. Together with the twelve pure
points these give 52,416,000 + 98,996 + 12 = 52,515,008.

[claims.json](claims.json) counts prefix rows in `retained` and other rows in `refill`.
The field `previous` refers to the previous repository result. The field `comparison`
uses PR #6 where available and the previous result elsewhere. The verifier compares
the reconstructed counts with the entire ledger.

## Proof

Use the [P48p Gram matrix](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/P48p.html)
G. The identification of G, minimum squared norm six and shell cardinality 52,416,000
are inherited lattice facts, as in the
[previous proof](../dim49-59-p48-reassignment/#construction-and-proof).
All local rows have squared norm six and every T satisfies T G Tᵀ = G.
The verifier checks the prefix once, records for every other row exactly which prefix
products exceed two, and checks all pairs of other rows selected together on each line.
The masks for forbidden and selected prefix rows must have empty intersection.
The direct replay provides a second way to establish the same cap.

The matrix multiplications accelerated with binary32 have integer inputs. Before use,
the verifier bounds the absolute sum of the 48 products by 48 times the two maximum
absolute entries, strictly below 2²⁴. Every partial sum is therefore exact. The isometry
tests use bounded integer arithmetic. The coordinate range is checked before signed
byte packing. All assigned heads must be distinct and avoid the reserved heads.

Keep each unassigned equatorial point (x/√6, 0), except those explicitly retired.
For every assigned head x on line i use both (x/√8, ±uᵢ/2), with unit tail uᵢ.
Each point has unit norm. Two points above one head have product 1/2. For distinct heads
the lattice minimum applied to their difference gives raw product at most three.
On the same line the stronger cap gives 2/8 + 1/4 = 1/2. Across lines the tail
bound gives 3/8 + 1/8 = 1/2. Equatorial pairs give at most 3/6 and equatorial
versus split pairs at most 3/√48. A pure unit tail has product at most 1/2 with an ordinary split.

The parent [tail checker](../dim49-59-p48-reassignment/verify.py) reconstructs the
unchanged tail lines, pure points, exceptions and retirements from the pinned parent data.
It checks the dimension, norms, tail inequalities and all exceptional interfaces, using
the distinct-head cap of three for exceptional versus ordinary points. The exclusion of
all reserved heads from the assignments is essential for that cap. See the
[exceptional-family formulas](../dim49-59-p48-reassignment/#exceptional-families).
Each assignment replaces one equatorial point by two. The count is therefore
52,416,000 + retained + refill + pure + exceptional − retired.

## Search and sources

We started from the 16,462 signed rows of the [25 December certificate](../dim49-59-p48-reassignment/).
Applying [three generators](../dim49-63-p48-caps/data/p48p_gens.npy) and supplementing the
orbits with norm-six sums gave 26,208,000 candidate lines. Scoring both signs gave
401 outside candidates blocked by one selected row, 5,539 by two, and 31,862 by three.
After changing the class we rescored candidates and repeated local exchanges.
A chain that removes and inserts the same number can free a specified row. Combining
compatible chains with shared deletions produced strict gains. We reached 16,492 rows
and then 16,500. We tried 145,728 group elements and chose sets of images by penalizing
overlaps, discounting rows that could be exchanged.

Smandych’s PR motivated tracking repeated signed heads across classes. We first improved
the size of the union by accepting profitable connected components of proposed changes.
We then treated both a same-line cap violation and a shared signed head as conflicts.
A proposed insertion could displace an assignment on another line and trigger further
exchanges there. The final per-line selections include these changes. The proof uses
only their literal coordinates and assignments.

The two PR verifiers and their input manifests were checked separately. Neither PR
implementation nor either set of submitted edits is needed for this construction.
The previous package supplies the lattice data, seed, tail families and source notices,
including [Ma](../dim49-59-p48-reassignment/Ma-LICENSE.txt) and
[Qiushi Engine](../dim49-59-p48-reassignment/Qiushi-LICENSE.txt).
See the [parent provenance](../dim49-59-p48-reassignment/#provenance) for the lift
and original data. The class, image choices and assignments have changed.
