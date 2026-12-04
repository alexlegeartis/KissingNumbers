# 38D: jointly changing Carder's octads and the star bank gives 662,552

An exact kissing construction with **662,552 points**, 12 more than our [662,540-point witness](../dim38-carder-octads-star-root-662540/) and 28 more than the 662,524 comparator recorded in [Henry Cohn's table](https://cohn.mit.edu/kissing-numbers/) on December 4, 2026. This is a lower bound, not an optimality claim.

## Octads and dense rows

Use the zero-based coordinate supports of Philip Carder's *Improved lower bounds for constant-weight codes A(n,d,w), d = 6 and 8*, [Zenodo version 24708014](https://doi.org/10.5281/zenodo.24708014), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The unmodified original is [mirrored here](../../../research/carder/zenodo-24708014/A38_8_8_3106.txt). The following three support substitutions are **our modifications**, not part of Carder's 3,106-word code:

| Remove | Insert |
| --- | --- |
| 1,11,12,19,24,25,33,34 | 1,12,19,24,25,33,34,37 |
| 0,4,15,29,30,33,34,36 | 0,10,15,18,29,30,33,34 |
| 9,11,12,14,18,21,24,34 | 9,11,12,14,18,24,34,37 |

The modified supports each have weight eight, and no two share more than four coordinates. Use all 128 even sign patterns per support to obtain **397,568** rays. Keep the **262,144** dense square-lift rays from the [previous proof](../dim38-binary-square-cosets-660280/): the four affine-coset minima are (10,8,8,6), and its dense-to-sparse estimates apply to any weight-eight octad and to the displayed star and root shapes.

## Joint sparse replacement

For every row below take both heavy signs at magnitude two, and all eight even-parity light signs at magnitude one.

| Heavy | Light coordinates |
| ---: | --- |
| 2 | 17,23,24,37 |
| 37 | 2,9,20,25 |
| 4 | 3,27,28,36 |
| 36 | 4,8,33,34 |
| 10 | 17,20,31,36 |
| 36 | 9,10,14,24 |
| 26 | 2,7,31,37 |
| 37 | 3,12,26,33 |
| 33 | 0,9,24,36 |
| 36 | 11,13,16,17 |
| 11 | 12,21,34,36 |
| 37 | 7,11,15,34 |
| 11 | 1,19,33,37 |

This gives **208** stars of squared norm eight. A star family forbids all four signed roots on each of its four heavy–light supports. Seven reciprocal support pairs reuse deletions, so there are (4 × (13 × 4 − 7) = 180) forbidden signed roots, leaving **2,632**. The star–star dot, unsigned octad–star load, and retained root–star dot are all at most four, with the octads represented by signs of magnitude one. Root–root and root–octad products satisfy the same cutoff directly. Thus after normalizing the rays, the total is **397,568 + 262,144 + 2,632 + 208 = 662,552**.

## Offline verification

From the repository root, with Node.js 18+:

```sh
node verifications/improved/dim38-carder-three-swaps-662552/verify.cjs research/carder/zenodo-24708014/A38_8_8_3106.txt
```

The checker pins the ordered source supports, applies the three literal swaps, and checks every angular inequality using integer dot products or the cited explicit dense estimates. Expected: support overlap 4, dense coset minima `10,8,8,6`, each of the three sparse comparison maxima 4, 180 root exclusions, 2,632 retained roots, 208 stars, and 662,552 total. No network access or search is used.
