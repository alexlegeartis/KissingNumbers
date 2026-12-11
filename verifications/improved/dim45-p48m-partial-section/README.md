# 7,655,929 kissing points in dimension 45

[Kremer’s 45D construction](https://github.com/calistra-labs/calistra-math-proofs/tree/244f0fa84ec6b13c999a5c31607353a96c8a4d41/kissing-lower-bounds) uses 56 complete families from a P48m section and a pole. We retain all 7,655,895 projected bodies, change their scalar heads and add **33 individually tilted directions**. With the positive pole the total is **7,655,929**, 33 above Kremer and 32 above our [previous one-point extension](https://github.com/alexlegeartis/KissingNumbers/tree/324f0fa54fc22ce3cbe33b174ead09bfb4634bbd/verifications/improved/dim45-p48m-partial-section/).

Kremer’s input file was `klb_d45_7655896.cklb1.txt`, SHA-256 `e3948f2e37893eb3fc62df3f999bf8ba8a206b14b16b0773abaf53978180fca5`. The [data archive](section.npz) contains the Gram matrix in a reduced basis, the change of basis U, the four normals and the section vectors. In row coordinates the Gram matrix changes to U G Uᵀ and the vectors are multiplied by U⁻¹ on the right. The verifier checks the supplied lattice directly and requires no download.

## Counting the complete families

Use the inner product of the supplied Gram matrix G. Write N for the four normal rows, K = N G Nᵀ, and v = x G Nᵀ for the profile of a lattice vector x. The projected body is

\[
p(x)=\sqrt{12}\,(x-v K^{-1}N).
\]

A family is specified by the class v adj(K) modulo 324 and the squared body length r. Append a scalar h/D with D = 2,400,000,000 and normalize the result. The classes, lengths and integer heads are in [witness.json](witness.json).

The checker proves positive definiteness, evenness and minimum six, then repeats the [D4 moment calculation](../dim44-d4-section/README.md) using the P48m section. It checks all 1,656 lifts of the two-normal section and obtains the four calibration counts 0, 20, 20 and 148. The affine formulas in [moments.py](../dim44-d4-section/moments.py) then give the family counts. Every class has a normal representative of squared length at most three. This also proves primitivity of the normal lattice by the minimum-six bound.

## Complete-family angles

Let s be 12 times the least squared normal length in the difference class of two bodies. Translating the difference of the lifts by a normal lattice vector realizes that minimum. The squared distance of distinct bodies is therefore at least d = 72 − s. When the norm-six population for that difference class vanishes, evenness improves this to d = 96 − s. In a single family d = 72 suffices since the squared length including the head is at most 72.

For two different families of lengths r and t with integer heads h and b, test

\[
(r+t-d)D^2+2hb\ \leq\ \sqrt{(D^2r+h^2)(D^2t+b^2)}.
\]

The checker compares integers, squaring only a positive left side. For the pole it tests twice the scalar head against the length before normalization.

## The 33 tilted directions

The extra directions start from length-squared 44 bodies in two classes. There are 25 anchors in (0, 216, 270, 162) and eight in (0, 216, 54, 162). Moving the anchors off their original lattice directions lets them clear nearby points simultaneously. The search optimized all scalar heights and individual directions, then rounded to integer data.

Write B for the 44 rows of `basis`, orthogonal to N. Set \(g=BGB^T\), \(L=324^2/12=8748\) and use \(g/L\) as the metric on body coefficients. Indeed, the body with coefficients u is \(\sqrt{12}\,u B/324\). The residue table supplies one coefficient residue for each class c, in lexicographic order. The checker verifies that \((u B+c N)/324\) is integral. This is a lift of the body with the required normal class. The determinant check makes the map from coefficients to bodies injective.

Each `tilted` entry in [witness.json](witness.json) has an anchor u and a 45-entry integer ray (z,t). Normalize the ray using the same body metric and the ordinary scalar metric on its last coordinate. Define \(Z=z g z^T+Lt^2\). For a complete-family point with coefficients v, squared body length s and scalar head h/D, the exact condition is

\[
  2(D z g v^T + L t h) \le \sqrt{L Z (D^2 s+h^2)}.
\]

For a distance lower bound d between u and v, write \(A=u g u^T\), \(a=z g u^T>0\) and \(E=A z g z^T-a^2\). Project z along u and apply Cauchy–Schwarz to the remainder. This gives

\[
  2 A z g v^T \le a L(44+s-d)+2\sqrt{E L s A}.
\]

The verifier rounds the upper radical up and the lower limit on the right of the angle test down. If the bound at d is insufficient, it proves the bound at d + 24 and checks the distance-d cases directly. There are no intermediate distances because lifts with a common normal profile have even squared lengths.

For those direct tests, enumerate either the family v or the difference shell u − v, whichever has fewer members. The [C++ enumerator](enumerate.cpp) supplies candidate lists using floating-point ellipsoids. **Completeness follows from integer tests.** Each list has the correct residue, exact norm, distinct coefficients and the population proved by the affine moment identities. An omitted or spurious point fails these checks. Filtering by the exact distance or recovered family norm leaves 358,447 products to check from 778,069 comparison vectors in 24 shells. The verifier also tests all 528 pairs of tilted rays, all pole inequalities and all 1,540 pairs of complete families.

## Replay

From the repository root, with Python, NumPy, SymPy and a C++17 compiler, run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verifications/improved/dim45-p48m-partial-section/verify.py --workers 12
```

[verify.py](verify.py) reproduces the [recorded result](verification.json). The replay needs only the supplied files and the parent verification packages in this repository.
