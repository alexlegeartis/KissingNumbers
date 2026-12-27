# 7,668,879 kissing points in dimension 45

Three length-squared 52 shells in a P48m section contribute **12,984 points**. The construction replaces the 264 individual additions above the 7,655,895-point family total in the [previous 45D result](../dim43-45-wider-exchanges/). This gives **12,720 more points** than 7,656,159 in the [26 December table](../../../upper_bounds/cohn_20261226_2121.json).

| Part | Points |
|---|---:|
| 53 fixed shells from the original 56, using the new heights | 7,387,107 |
| Three new shells, 4,328 each | 12,984 |
| Three individually adjusted shells, 89,596 each | 268,788 |
| **Total** | **7,668,879** |

## Replay

From this directory use Python 3, NumPy and g++ with C++17, OpenMP and signed 128-bit integers.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --workers 8 --cache /tmp/kn-45-shells
```

The cache is optional. Every run checks the integer coordinates, distinctness and proved population of each enumerated shell. A fresh run includes the enumeration of the 4,126,944-point central shell. The verifier uses several GB of memory. Use `--save DIRECTORY` to write the three arrays of adjusted integer rays. All other rays are specified by [families.json](families.json). Run with assertions enabled.

## Construction

The minimum six, projection, residue table and affine moment counts come from the [P48m section](../dim45-p48m-partial-section/), using the [D4 moment identities](../dim44-d4-section/). The verifier recomputes the four calibration counts 0, 20, 20 and 148. It reuses the [shell enumerator](../dim41-45-tilted-exchanges/verify.py). Floating-point enumeration supplies candidates. The exact counts certify completeness.

Each row of the JSON file gives a zero-based class index, squared body length r and scalar height numerator h. Classes are ordered lexicographically by residue of the normal component modulo 324. Let G be the section Gram matrix in the 44-coordinate kernel basis and L = 8,748. A body x has the indicated coefficient residue and xGxᵀ = Lr. Form the anchor (Dx,h) with D = 1,000,000. Normalize every ray separately in the metric M = diag(G,L).

Families 56, 57 and 58 have class indices 9, 118 and 124. Appending them directly to the old configuration would violate the angular condition. We changed the common heights and concentrated the remaining conflicts in three length-squared 60 families, numbered 5, 16 and 39. In each of these families we replaced every anchor by one individually chosen direction. This keeps all three new shells intact.

For each movable anchor the generator works in orthonormal coordinates and iteratively projects onto the tangent half-spaces from its nearby fixed points. It then maps back to coefficient coordinates and rounds after multiplying by 10⁹. The projection routine supplies proposals only. The integer tests must accept a replacement for **every** movable anchor.

## Exact checks

For distinct bodies the squared distance in G/L is at least d = 72 minus twelve times the least squared normal length in the difference class. If that first shell is empty, the bound rises by 24. Within a family use d = 72. Further possible squared distances increase by multiples of 24 by evenness of the ambient lattice. Thus for two anchors of lengths r and s with height numerators h and t, the cosine is at most

    ((r+s-d)D²/2 + ht) / √((D²r+h²)(D²s+t²)).

The verifier uses integers to bound this expression for every family pair, including within each family. For fixed anchors it requires a bound of 1/2.

If two unit vectors have product at most c and one moves by chord length at most δ, their new product is at most c + δ√(1−c²) for the positive c and small δ used here. Indeed, for an original product u ≥ 0, decompose along the moving vector before the change. The parallel contribution is at most u and the perpendicular one is at most δ√(1−u²). This sum increases up to c in the ranges below. For u < 0 the trivial bound δ suffices. For two moving vectors apply the inverse of the smallest plane rotation of the second vector to both final vectors. The first is then within the sum of the two chord bounds of its anchor.

* **One moving vector.** The verifier checks each displacement against 0.0265. An anchor cosine at most 0.476 is safe since 0.476 + 0.88 × 0.0265 < 1/2 and √(1−0.476²) < 0.88. For four shells it also tests tighter row-specific bounds. Whenever these bounds do not suffice it verifies the bound at d + 24 and tests every distance-d contact directly.
* **Two moving vectors.** All distinct anchor cosines are at most 0.4668. A total displacement at most 0.0372 is safe since 0.4668 + 0.89 × 0.0372 < 1/2 and √(1−0.4668²) < 0.89. A pair exceeding this displacement must have one displacement above 0.0186 and the other above 0.0107. The verifier compares these two lists directly, excluding only the unique occurrence of each row itself.

For direct checks the required inequality is 2aMbᵀ ≤ √((aMaᵀ)(bMbᵀ)). For a fixed neighbor [contacts.cpp](contacts.cpp) uses the product of the two integer square roots as a conservative right-hand side. The Python verifier checks the size bounds for the integer kernels. For pairs of adjusted rays it squares only positive signed products using arbitrary-precision integers. The angular bound proves distinctness of the final unit vectors. The construction gives a lower bound and makes no optimality claim.
