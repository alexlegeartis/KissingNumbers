# 7,655,897 kissing points in dimension 45

[Kremer’s 45D construction](https://github.com/calistra-labs/calistra-math-proofs/tree/244f0fa84ec6b13c999a5c31607353a96c8a4d41/kissing-lower-bounds) uses 56 complete families from a P48m section and a pole. We keep all 7,655,895 projected bodies, change their scalar heads and include **one point from a further family**. With the positive pole the total is **7,655,897**, one above Kremer and 648 above our [earlier P48n construction](../dim45-p48n-d4-heads/).

Kremer’s input file was `klb_d45_7655896.cklb1.txt`, SHA-256 `e3948f2e37893eb3fc62df3f999bf8ba8a206b14b16b0773abaf53978180fca5`. The [data archive](section.npz) contains the Gram matrix in a reduced basis, the change of basis U, the four normals and the section vectors. In row coordinates the Gram matrix changes to U G Uᵀ and the vectors are multiplied by U⁻¹ on the right. The verifier checks the supplied lattice directly and requires no download.

## Counting the complete families

Use the inner product of the supplied Gram matrix G. Write N for the four normal rows, K = N G Nᵀ, and v = x G Nᵀ for the profile of a lattice vector x. The projected body is

\[
p(x)=\sqrt{12}\,(x-v K^{-1}N).
\]

A family is specified by the class v adj(K) modulo 324 and the squared body length r. Append a scalar h/96 and normalize the result. The classes, lengths and integer heads are in [witness.json](witness.json).

The checker proves positive definiteness, evenness and minimum six, then repeats the [D4 moment calculation](../dim44-d4-section/README.md) using the P48m section. It checks all 1,656 lifts of the two-normal section and obtains the four calibration counts 0, 20, 20 and 148. The affine formulas in [moments.py](../dim44-d4-section/moments.py) then give the family counts. Every class has a normal representative of squared length at most three. This also proves primitivity of the normal lattice by the minimum-six bound.

## Why the extra point fits

Let s be 12 times the least squared normal length in the difference class of two bodies. Translating the difference of the lifts by a normal lattice vector realizes that minimum. The squared distance of distinct bodies is therefore at least d = 72 − s. When the norm-six population for that difference class vanishes, evenness improves this to d = 96 − s. In a single family d = 72 suffices since the squared length including the head is at most 72.

For two different families of lengths r and t with integer heads h and b, test

\[
(r+t-d)96^2+2hb\ \leq\ \sqrt{(96^2r+h^2)(96^2t+b^2)}.
\]

The checker compares integers, squaring only a positive left side. For the pole it tests twice the scalar head against the length before normalization.

The exceptional lift has class (0, 216, 54, 162), r = 44 and h = 367. The distance estimate alone is too weak against class (216, 108, 216, 216). We supply **all 905 lifts** of that family with a common normal profile. Distinctness and the moment count prove completeness. The largest value of twice the body inner product with our chosen point is exactly **16**. Substituting this value for r + t − d proves the remaining inequalities. The verifier checks 1,596 pairs of families, including this direct comparison.

## Replay

From the repository root, with Python, NumPy, SymPy and a C++17 compiler, run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verifications/improved/dim45-p48m-partial-section/verify.py --workers 12
```

[verify.py](verify.py) reproduces the [recorded result](verification.json). The search used enumeration to choose the exceptional lift and a discrete search for the scalar heads. Neither search is needed for verification.
