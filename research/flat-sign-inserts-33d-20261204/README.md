# 33D: all uniform-body sign inserts fail against Carder's dense stock

4 December 2026. **Scoped no-gain result, not a bound on the 33D kissing number.** Start from Philip Carder's exact [370,588-point 33D witness](https://doi.org/10.5281/zenodo.24707886), using the unmodified [offline certificate](../carder/zenodo-24707886/kissing-33-370588-certificate.txt). Keep every dense binary ray and every complete octad sign bank, but permit arbitrary changes of each bank's parity and arbitrary deletion of old explicitly listed sparse points. Add any number of new rays with the same absolute entry on every one of the first 32 coordinates and arbitrary real last entry. Each ray may have its own magnitude, signs and last entry; zero first coordinates (pure heads) are allowed. There is no gain within this whole family.

This is why “use a different affine sign coset and flip the octads” is not a full-layer route in 33D. The mechanism below concerns equal-magnitude bodies, not the nonuniform deformations recently used in 34D and 35D.

## Dense clearance and root price

Normalize a nonzero body by scaling its entry magnitude to one, so the vector is (s,h) with all body signs ±1. The 32-body code is linear and has covering radius exactly six. The verifier computes its quotient Cayley graph over the 15 binary parity syndromes; the numbers of syndromes by distance 0 through 6 are 1, 32, 496, 4,960, 15,109, 11,392, 778. Thus the inner product against some unnormalized dense sign vector is at least 32−2·6=20. Angular clearance mandates 20² ≤ 8(32+h²), hence |h|≥√18.

All four sign variants of the root 4e_j+4e_32 belong to Carder's sparse stock for each j=0,…,31. The root whose signs align with the new ray has raw dot 4(1+|h|), which is strictly too large: 2(1+|h|)² > 32+h² for |h|≥√18. These are 32 distinct mandatory removals for even **one** new ray. A pure head likewise conflicts with at least 32 such roots.

## An entire layer has at most four rays

There are 420 octads containing coordinate 32. In each, the all-aligned signing has dot 2(7+|h|). For √18 ≤ |h| < 7+√34 it violates the angular cutoff, because (7+|h|)²>2(32+h²). Thus for a ray in this range, the common parity on each such octad must be opposite to the ray's sign parity on that octad. Compare any two rays in that range with the same sign of h. Their sign difference on the first 32 coordinates is orthogonal over F₂ to all 420 seven-coordinate masks. These masks have rank 32 (exact elimination in the replay), so both rays have the same body sign direction. They lie on an arc from arctan(√18/√32) to π/2 for that head sign, of width <π/3 since the head component is already at least 3/5. At most one is allowed.

For |h| ≥ 7+√34, including pure heads, the normalized head magnitude is strictly greater than √3/2. Two rays with the same head sign therefore have dot >1/2 by Cauchy on the remaining components. There is at most one such ray per head sign. The total new bank is at most four; if nonempty, its mandatory old-root charge is at least 32. Allowing all 1,837 octad parities to change for free does not affect the conclusion.


## A 34D/35D one-spike split does not carry over unchanged

The same certificate shows a second, independent obstruction. Start with any dense parent sign vector and remove its opposite pair. A proposed daughter has 31 body entries with the original signs and common magnitude b>0, reverses the remaining sign at coordinate j with magnitude a≥2b, and has any last coefficient. It cannot coexist with both the remaining dense stock and all four original roots on the support {j,32}. In fact there is a weight-eight codeword containing every chosen j (enumerated in the replay). The resulting retained dense ray has raw dot 17b+a with the daughter. A signed head root has raw dot 4(a+|h|), for h the last coefficient.

Normalize the daughter and multiply its three magnitude parameters by sqrt(2), writing (A,B,H). Dense and head-root clearance implies 17B+A≤4, A+H≤1, and B≤A/2. Unit norm requires 31B²+A²+H²=2. For fixed A,B we may take H=1−A to upper-bound that quadratic. The remaining polygon has vertices (A,B)=(0,0),(1,0),(1,3/17),(8/19,4/19). The maximum positive quadratic value at those vertices is 568/289<2, so the daughter is impossible. The proof does not rule out a shape with several nonuniform body coordinates, or a coupled change that prices actual root deletions.

## Offline replay

From the repository root with Node.js 18+:

```sh
node research/flat-sign-inserts-33d-20261204/verify.cjs research/carder/zenodo-24707886/kissing-33-370588-certificate.txt
```

The checker pins the original SHA-256, computes the covering radius exactly, checks rank of the head octad masks, and checks all 128 signed roots used in the proof. To escape this barrier consider nonuniform body amplitudes, or jointly change the octad support bank rather than only its parities. No record table was changed.
