# Coupled exchanges in 41, 43, 44 and 45 dimensions

| Dimension | Previous lower bound | Retained points | Inserted points | Lower bound | Gain |
|---:|---:|---:|---:|---:|---:|
| 41 | 1,460,074 | 1,460,022 | 54 | **1,460,076** | +2 |
| 43 | 2,921,627 | 2,921,626 | 34 | **2,921,660** | +33 |
| 44 | 4,940,965 | 4,940,961 | 8 | **4,940,969** | +4 |
| 45 | 7,656,010 | 7,655,068 | 1,075 | **7,656,143** | +133 |

The comparisons are the [previous certificates](../dim41-45-tilted-exchanges/) and the [26 December 2026 table](../../../upper_bounds/cohn_20261226.json). These are constructive lower bounds. Optimality is open.

## Replay

Run the following command here with Python, NumPy and a C++17 compiler.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --workers 3 --cache /tmp/kn-coupled
```

The cache is optional. Give this package a separate directory because its 41D families come from 42D. Add a dimension number to run only that case. Enumeration from scratch can take tens of minutes.

[verify.py](verify.py) compares the computed counts with [claims.json](claims.json). It imports the earlier shell enumerator and exact integer tests. The enumeration stage uses a floating-point triangular factor to generate candidates. Each shell must match its inherited cardinality exactly after checking integer norms, residues and distinctness. The same checks apply to cached coordinates. We inherit the unchanged angles, the parent lattice facts and the shell counts from the linked proofs. The replay covers all changed pairs.

All indices start at zero. Normalize every ray separately. For metric M, the verifier accepts a pair of rows x and y if twice their scalar product is nonpositive or its square is at most the product of their squared norms. The comparison also proves distinctness. Integer arrays used in the search store only the final rays, deleted bodies, family numbers and rotation data. The numerical optimizer is unnecessary for verification.

## 41D — two polar simplices

Use the [42D affine section](../dim41-43-affine-sections/configuration_42.npz). Let G be its body Gram matrix, r the squared body radius, H the eight integer head coordinates and h the third entry of H. Keep the following 150 families.

* Keep the radius-18 family and the two radius-16 families with |h| = 24.
* Keep the twelve radius-14 families with |h| = 12.
* Keep the 63 radius-12 families with squared head length below 576.
* Keep all 72 radius-10 families.

Use (24x,h) in metric diag(G,6) for a body x. This replaces H by two equal entries h. For each family pair the old and new angle cutoffs are integers bounding twice the body product in G. The body residues c and b satisfy Gc = Gb = 0 modulo 3. Thus twice the product is 2cᵀGb modulo 18. The verifier rounds the old cutoff down to this residue and checks that the new cutoff allows it.

Recenter the 495 bodies of family 38 at height zero. Check all their products directly. The resulting 1,460,064 points have the same count as the complete families in the earlier 41D construction. The new choice of the two largest noncentral families admits six short bodies at **each** pole. At each pole their Gram in G/3 has diagonal 10 and off-diagonal −2. We optimized their directions together with 42 obstructing points. Delete the rows of `remove` from the corresponding `groups` in [gain41.npz](gain41.npz) and insert its 54 `rays` in metric diag(G,6).

## 43D — a trade with a pure direction

Use the 119 complete families, 3,699 individual body points, eight pure directions and fifteen inserted rays of the [previous 43D witness](../dim41-45-tilted-exchanges/#43d). Remove row 4 of the pure directions in [parent43.npz](../dim41-45-tilted-exchanges/parent43.npz). Insert [34 integer rays](gain43.npz) in metric diag(G,3I₃). The verifier tests them against all other inserted points, the surviving individual rays and every complete family member.

We searched the 30,240 short dual vectors for promising head coordinates, then allowed a perturbation in all 43 coordinates. An initial set of 24 worked with every old point. Repeating the search with the pure directions omitted, then testing which ones could return, gave nine more rays for the loss of one direction. Finally we gave the removed direction a nonzero body and optimized it against the enlarged set. This supplied the 34th ray.

## 44D — a common rotation in several planes

Use only the 17 families of the [D4 section](../dim44-d4-section/), expressed in the [previous frame](../dim41-45-tilted-exchanges/frame.txt). Family 7 is the core. Write M = BGBᵀ for the metric in this frame. Append all eight rows of [gain44.npz](gain44.npz) to the noncore families, then rotate this entire set, leaving the core fixed.

The archive gives an integer skew-symmetric matrix K. For row vectors put A = MK / 10¹⁴ and R = (2I+A)(2I−A)⁻¹. The identity AM + MAᵀ = 0 proves that R preserves M. The verifier proves that (3/250)² M − AMAᵀ is positive definite by fraction-free elimination. Consequently the operator norm of A is below 0.012. The identity

    ‖x(2I−A)‖² = 4‖x‖² + ‖xA‖²

gives the same bound on the norm of R−I. The core-to-outer products of the original families are at most 0.487 by the normal representative bounds. They stay below 0.499. The verifier solves for positive integer multiples of the eight rotated rows exactly and tests them against the core. Products against outer families and among the eight rows are checked before rotation.

We started at radius-52 bodies with one obstructing radius-60 family. Their limiting product 28/√3120 slightly exceeds one half. We minimized the largest tangent product with the obstructing neighbors, then fitted a single rotation and optimized all eight directions together. This gives four more points than the preceding rotation.

## 45D — moving shared neighbors

Start with the complete [7,656,010-point witness](../dim41-45-tilted-exchanges/#45d), including its 30 deletions and 35 insertions. Use the same metric diag(BGBᵀ,8748), family numbering and head denominator 2,400,000,000. Remove 265 points from family 13, 420 from family 44 and 257 from family 48 according to `groups` and `remove` in [gain45.npz](gain45.npz). Insert all 1,075 rows of `rays`. The gain is 1,075 − 942 = 133.

The search found 149 candidates near radius-44 bodies in three classes. Separate local fits succeeded for 133 of them. Some fits required different displacements of the same neighbor. We gave each distinct neighbor a single variable, optimized all 1,075 rows jointly, and repeatedly scanned the complete configuration for further violations. The replay enumerates all 56 families, checks both rounds of deletions, and compares every inserted row against every surviving family, the 145 inherited individual rays and every other inserted row.

## Why a pure direction alone did not improve 42D or 46–48D

These observations fix every old point. They only exclude inserting one more vector supported entirely on the head subspace.

* In 42D the six pure directions form a regular hexagon. Every unit direction in that plane has product at least √3/2 with a vertex.
* In 47D and 48D use the scaled D4 normal space in the [P48m section](../dim44-d4-section/). Its roots give 24 normalized points in the full minimum shell. A hyperplane perpendicular to one of them leaves three orthogonal antipodal pairs in the residual normal space. Any unit vector there has a product at least 1/√3 with one of those six points. In four dimensions let a and b be the two largest absolute coordinates, in decreasing order. Then 1 ≤ a² + 3b² ≤ (a+b)². One of the roots has product (a+b)/√2 ≥ 1/√2.
* In 46D use the [27 pure directions](../dim41-46-p48-heads/data/candidate_46.npz) after normalization. Their off-diagonal products are 1/4 and −1/2. For each unit vector in the six-dimensional head span, the first four moments of its products t with the 27 points are 0, 1/6, 0, 1/16. To see this, subtract the uniform sphere moment tensor from the empirical moment tensor at each degree k. The squared norm of the difference is the mean of the k-th powers of all 27² Gram entries minus the uniform sphere moment. The Gram counts below give zero for each difference.

If all products t are at most 1/2 then (1+t)(1/2−t)(t+1/4)² is nonnegative. Its mean is zero by these moments. Thus every product is −1, −1/4 or 1/2. Without −1, the zero mean would give second moment 1/8. Hence the only candidates are antipodes of the 27 points. Each violates the angle with 64 occupied families comprising 1,008 points. The following code checks the finite 46D inputs from this directory.

```python
import numpy as np

a = np.load('../dim41-46-p48-heads/data/candidate_46.npz')
p = a['pure_directions'].astype(np.int64)
h = a['head_numerators'].astype(np.int64)
g = p @ p.T
assert np.all(g.diagonal() == 48)
assert np.unique(g, return_counts=True)[0].tolist() == [-24, 12, 48]
assert np.unique(g, return_counts=True)[1].tolist() == [270, 432, 27]
m = a['r3'] * int(a['head_denominator'])**2 + (h*h).sum(1)
v = -p @ h.T
blocked = (v > 0) & (4*v*v > 48*m)
assert np.all(blocked.sum(1) == 64)
assert np.all(blocked @ a['weights'] == 1008)
```
