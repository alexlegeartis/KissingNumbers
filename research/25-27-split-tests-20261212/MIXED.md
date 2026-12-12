# A bound on two replacements of a mixed Leech point

The proof applies to the [source configurations and the earlier switch families](../25-27-centres-and-frames-20261212/) in dimensions 26 and 27. Use unit coordinates in the argument. [split.py](split.py) multiplies the coordinates by √128 to use integer products.

Split the body into the reference octad I and its complement J. The tail has dimension two or three. There are 69,120 mixed Leech points u = p + b with p in I, b in J and both of squared length 1/2. Write w = p − b, so u and w are orthonormal.

## Statement

Remove one retained mixed point u. At every site in the 132 frames specified below, consider two distinct unit replacements

    x± = λu + εw ± H + T±,

where H is an arbitrary 24-dimensional displacement and T± are tails of equal length. The mean body must be in the span of p and b. Both new points must satisfy all product constraints, including the one with each other.

* If the tails are opposite, then **λ ≤ 9/11**.
* With any two equal-length tails, **λ ≤ 11/13**.

For comparison, a radial split at contact has λ = √3/2. The result also allows displacements away from the original ray and unequal octad and complementary coefficients. It leaves open more distant points, mean bodies outside this plane, unequal tail lengths, changes to the required neighbours and the three exceptional frames.

| Dimension | Mixed sites in the source | Covered sites in the source | Sites in each exceptional frame in the source |
|---:|---:|---:|---|
| 26 | 64,874 | 63,488 | 472, 448, 466 |
| 27 | 56,512 | 55,296 | 384, 320, 512 |

The same three frames are exceptional in both dimensions. In the numerical search we tried replacing each of the 1,386 and 1,216 remaining sites by a pair. Initial bodies used either a radial projection or a contraction of one of p and b by 1/√2. We ranked the diagonal tails by the total squared product violations, then used L-BFGS on both vectors with normalization and repeated updates of the nearby constraints. Further runs let neighbouring lifts and deformed rows move too. None gave a verified gain. These experiments do not exclude the exceptional frames.

## Verified inputs to the inequality

1. **Tail constraints.** For each line with direction eᵢ ± eⱼ in the tail we require a pair of existing points with a common body g and opposite tails ±(eᵢ ± eⱼ)/√8. Their bodies satisfy g·p ≥ 1/4 and g·b ≥ 1/4. The checker uses only the 8,192 and 24,576 lifts with squared block lengths (32,64,32) in the integer normalization common to the respective source and all switches. Precisely 67,584 of the 69,120 mixed sites have this property. They form 132 whole frames. A frame groups octad heads with the same 32 signed complementary heads.
2. **Row constraints.** For each occupied octad head p there is a remaining equatorial pair p ± c with c perpendicular to b. Before removing u the checker finds at least five such signed pairs per occupied row in 26D and four in 27D, counting the possible pair along b. It checks the source and the fixed portion of each family separately, and checks that all optional mixed points use covered rows.
3. **Contact constraints.** For every mixed u there are 1,024 mixed shell points v satisfying p·v = 3/8 and b·v = 1/8. Thus y = u−v is a Leech lattice vector of unit length with squared block lengths (1/4,3/4). All 122,880 shell rows of this type remain. At least 896 of the v remain in 26D and 744 in 27D, even using just the intersection of the source and fixed family rows. The proof uses any 720. In particular, as long as conditions 1 and 2 and the y layer are preserved, up to 176 or 24 further mixed deletions respectively leave this argument valid.
4. **Moments.** For the uniform distribution on the 1,024 contacts set m = 2y−u. The checker verifies the exact identities

       E[m] = −w/2,
       E[m mᵀ] = (Id − u uᵀ + w wᵀ)/8.

   In integer coordinates the unaveraged second moment is 16384 Id − 128 u uᵀ + 128 w wᵀ, using the scaled u and w. For these products binary32 sums small integers exactly, since 1024 × 24² < 2²⁴. The checks use no numerical eigenvalue tests.

## Bounding the tail

Suppose λ > 9/11. Since the two replacements have mutual product at most 1/2, their mean has squared length at most 3/4. In particular λ < 1 and |ε| < λ. Write

    A = 1−λ,     k = A/λ < 2/9,     r = ε/A,     h = H/A,
    d = u·h,    z = w·h.

Equal tail lengths and the unit norms give d = −krz. Condition 1 bounds the product of g with the mean body from below by λ/2. For a designated tail vector t, each replacement must pass both signs of the guard. Adding these two inequalities for the two replacements gives

    |T+·t| + |T−·t| ≤ A.

For opposite tails, every |Tᵢ ± Tⱼ| is at most √2 A. For arbitrary tails each of these quantities is at most 2√2 A. In two or three coordinates the sum of the two largest absolute entries dominates the Euclidean norm. Consequently the squared tail length is at most 2A² in the first case. In the second case the individual bound alone would give 8A². Instead put U = (T+ + T−)/2 and V = (T+ − T−)/2. Both satisfy |U·t|, |V·t| ≤ A/2, so the common squared length is ‖U‖² + ‖V‖² ≤ 4A².

It remains to prove **r² + ‖h‖² ≤ 8**. Averaging the squared norms then gives 1 ≤ λ² + 10A² for opposite tails and 1 ≤ λ² + 12A² otherwise. Dividing by 1−λ proves the stated bounds.

## Bounding the body

For every y in condition 3 let F = 2y·h. Testing the two replacements against y gives |F| ≤ 1 + r/2, hence r ≥ −2. At each surviving v the corresponding inequality gives |2d−F| ≤ 1−r/2. The moments in condition 4 yield

    E[F] = d − z/2,
    8 E[F²] = ‖h‖² + 7d² − 8dz + z².

**Negative r.** Put q = −r in [0,2]. The mean bound implies

    |z| ≤ (1−q/2)/(1/2−2q/9).

This decreasing expression is at most 2, and at most 3/2 for q ≥ 3/2. With a = kq, use (1−a)(7a−1) ≤ 3a, which follows from 7a²−5a+1 > 0. Thus

    r² + ‖h‖² ≤ 8−8q+3q² + (1−a)(7a−1)z²
               ≤ 8−8q+3q² + (2q/3)z² ≤ 8.

The last step uses the two bounds on |z| over their respective intervals.

**Nonnegative r.** The two remaining row neighbours p ± c imply λ + ε + A|d+z| ≤ 1 by averaging over c for each replacement. Write Z = |z|. Then 0 ≤ r ≤ 1 and Z ≤ 9(1−r)/7. On a fraction f = 720/1024 = 45/64 of the contacts, use |F| ≤ 1−r/2 + 2krZ from the inequality at v. Use the original bound on the others. Substitution in the second moment bounds r² + ‖h‖² − 8 from above by

    P = 8[(1−f)(1+r/2)² + f(1−r/2+2krZ)²]
        − Z² − 8krZ² − 7k²r²Z² + r² − 8.

For fixed r and Z this is convex in k since 32f−7 > 0. At k = 0 it is 3r² − 13r/4 − Z² ≤ 0. At k = 2/9 it is convex in r, with quadratic coefficient 3 − 5Z/2 + 62Z²/81 > 0. The value at r = 0 is −Z². At the other endpoint r = 1−7Z/9, put s = 7Z/9 in [0,1]. The polynomial is

    62s⁴/49 − 275s³/98 − 16s²/49 + 13s/28 − 1/4.

Its coefficients in the degree-four Bernstein basis are −1/4, −15/112, −85/1176, −601/784 and −81/49. Since the basis functions are nonnegative on [0,1], the polynomial is negative there. This finishes the body estimate.
