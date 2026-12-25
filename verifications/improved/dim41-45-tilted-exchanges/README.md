# Local exchanges and a relative rotation in dimensions 41, 43, 44 and 45

| Dimension | Reviewed bound | New lower bound | Gain | Construction |
|---:|---:|---:|---:|---|
| 41 | 1,460,070 | **1,460,074** | +4 | Six rays near one pole and four near the other |
| 43 | 2,921,612 | **2,921,627** | +15 | Tilt the bodies as well as the heads |
| 44 | 4,940,964 | **4,940,965** | +1 | Rotate the outer families while fixing three rays |
| 45 | 7,656,005 | **7,656,010** | +5 | Move thirty blockers to admit five extra rays |

The comparisons are with [Kremer's December 17 release](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-lower-bounds/december-17) and the [December 25 table](../../../common/cohn_20261225.json). Ma also reported 1,460,070 in 41D. The claims concern explicit lower bounds. Optimality and priority beyond those sources are open.

## Replay

From this directory run `python3 -B verify.py` with NumPy and a C++17 compiler. The default is three enumeration workers. For a single dimension and reusable enumeration files, run for example

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py 44 --workers 3 --cache /tmp/kn-tilts
```

[verify.py](verify.py) checks the finite changes and the counts in [claims.json](claims.json). [enumerate.cpp](enumerate.cpp) generates candidates in a reduced basis. Its floating-point decisions need no error assumption for acceptance. Each recovered shell must have the previously proved population, with pairwise distinct coordinates, the correct residue and exact norm. The cache is subjected to the same tests. The four basis arrays affect only enumeration. A fresh replay can take tens of minutes.

Normalize each ray independently. In a metric M the test for two rays a and b is that twice the signed product is at most the square root of the product of the two squared norms. We square only positive left sides. This also proves distinctness. We inherit the stated base geometry and shell populations from the linked constructions. The replay verifies every newly required comparison.

## 41D

Start with the 151 complete families of [the affine section](../dim41-43-affine-sections/). Discard both pure directions. In the notation of its archive the heads have only the last two entries nonzero and equal. For body Gram G, use the metric diag(G,6) and represent an old point by (4x,H₈). Its body satisfies xᵀGx = 3r. Delete each row of `remove` in the matching zero-based family `groups` in [change41.npz](change41.npz). Insert the 62 integer rows of `rays`.

We searched the 30,240 short dual bodies for sets whose scaled Gram has diagonal ten and off-diagonal entries −2. Six such bodies sum to zero. This gave a regular simplex in one polar cap. We used four in the opposite cap. Optimizing these directions alone left conflicts in the radius-14 families. We let exactly the 52 incident old points move too, minimizing squared positive excesses over a slightly tightened angular cap on the unit sphere. The exact test uses all retained points. The resulting population is 1,460,064 − 52 + 62.

## 43D

Use the [43D original archive](../dim41-43-affine-sections/configuration_43.npz) with Kremer's [replacement heads](parent43.npz). Append its `additional_bodies` to the 3,165 original rows. Keep 119 complete families, 3,699 individual points and eight pure directions. The metric is diag(G,3I₃). A family member has coordinates (Dx,H) with the original family denominator D. Use the individual denominator for individual points. A pure point has body zero.

For every short dual body we estimated the largest product in each complete family by testing which short differences actually attain the required norm. A three-dimensional grid search and local head optimization found near misses. We then allowed small changes in all forty body coordinates. The fifteen new integer rows of [change43.npz](change43.npz) are in `rays`. The `anchors` record their search origins. The replay checks every new ray against all 2,917,905 complete-family members, the individual points, the pure directions and all other new rays.

## 44D

Use [the seventeen projected families](../dim44-d4-section/) and the three extra rays in [parent44.json](parent44.json). A body in the [kernel basis B](frame.txt) has coefficient vector x, metric M = BGBᵀ and squared norm 8,748r. Its ambient projection is xB/324. The family label c fixes the residue by xB + cN ≡ 0 modulo 324. Index 7 of the JSON is the unique radius-72 family. Call it the core.

The successful anchor has label (0,162,162,108) in the frame used by the verifier. We searched radius-52 bodies with one obstructing radius-60 family. The worst allowed product there is 28/√3120, just over 1/2. For each body we sought a unit tangent direction whose largest product with the obstructing neighbors was small. The best candidates needed a displacement close to 0.1. The core prevented the last step. Its separation from the other families left room to rotate them together.

Insert the row z of [change44.npz](change44.npz) and apply the following isometry to z and every noncore family. Keep the core and the three inherited rays fixed. Project the two `planes` rows off the span of those three rays in metric M, obtaining a and b. Set

    H_a(x) = x − 2 ⟨x,a⟩ a / ⟨a,a⟩
    U = H_b H_a.

The replay uses integer multiples of each projected normal. Both reflections fix the three rays. The operator norm of U − I is twice the sine of the angle between a and b, verified to be below 0.01. Every original core-to-family product is at most 0.49 by the shortest normal representative bound in the parent proof. Thus these products stay below 1/2. All noncore mutual products are preserved. We test z directly against all noncore families, Uz against the core, and all four extra rays against each other. The three inherited rays are also checked directly against all original families. For long integer linear forms the verifier uses integer division with an outward remainder bound and an exact fallback.

## 45D

Use all 56 families and all 110 tilted rays of [parent45.json](parent45.json), with no pole. Use the metric diag(BGBᵀ,8748) in the basis of [the 45D section](../dim45-p48m-partial-section/). A complete-family point is (Dx,h) with D = 2,400,000,000. The radius is xᵀBGBᵀx / 8,748.

Five radius-44 anchors of class (0,216,270,162) had similar small obstructions in family 13 of radius 48. We optimized them jointly with the thirty distinct blockers. Delete the thirty `remove` rows of [change45.npz](change45.npz) from family 13 and insert all 35 rows of `rays`. The first five are new, followed by the moved blockers.

The replay inherits the parent minimum six, the normal section and the spherical moment formulas. It recomputes the four calibration counts, family populations and family angle bounds. It tests all 145 individual rays against each other and the retained portions of all families. For an anchor of radius r and family of radius s the squared body distance is at least d from the shortest normal representative, increasing by multiples of 24. When the anchor itself belonged to the family, it has been removed. The bound therefore applies also in that case. Decomposing the ray along the anchor gives the same Cauchy bound as in the 45D section proof. If needed, we prove the bound at d + 24 and enumerate all cases at d, either by their complete family or by their differences. The test filters deleted points before taking the maximum.

## Sources

The three parent data files and the frame are verbatim from the [Calistra release](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-lower-bounds/december-17), renamed locally. See the [Calistra MIT notice](Calistra-LICENSE.txt) and the [project MIT notice](../../../LICENSE). The new rays, removals and rotation are specified by the four change archives. The proof uses the final integers and does not rely on the numerical search finding a maximum.
