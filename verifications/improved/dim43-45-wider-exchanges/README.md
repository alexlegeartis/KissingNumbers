# Local exchanges in 43D and 45D and a larger rotation in 44D

| Dimension | [Previous bound](../dim41-45-coupled-exchanges/) | Retained | Inserted | New lower bound | Gain |
|---:|---:|---:|---:|---:|---:|
| 43 | 2,921,660 | 2,921,556 | 116 | **2,921,672** | +12 |
| 44 | 4,940,969 | 4,940,961 | 19 | **4,940,980** | +11 |
| 45 | 7,656,143 | 7,654,113 | 2,046 | **7,656,159** | +16 |

The gains over the [26 December table](../../../upper_bounds/cohn_20261226.json) are 45, 15 and 149. In 44D and 45D we rebuild from earlier configurations. The retained column counts the points left in those configurations before the insertions.

## Replay

Run from this directory with Python 3, NumPy and a C++17 compiler. Give the cache a fresh directory or reuse the one from the preceding coupled exchanges. Add a dimension number to check just one construction.

```sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py --workers 8 --cache /tmp/kn-wider
```

[verify.py](verify.py) checks [claims.json](claims.json) against the integer data in this directory. The [preceding verifier](../dim41-45-coupled-exchanges/verify.py) supplies the 44D frame, the 45D exchange routine and several exact tests. The [shell enumerator](../dim41-45-tilted-exchanges/verify.py) checks all norms and residues, distinctness and the full inherited shell counts, including when reading cached data. We use the parent proofs for those counts, the lattice minima and unchanged angles. The numerical search is unnecessary for replay. Enumeration and the large matrix products can take tens of minutes.

All indices start at zero. Normalize each ray separately in the indicated metric. For a scalar product p and squared norms a and b, test p ≤ 0 or 4p² ≤ ab. This also excludes coincident points. Every deletion must identify an existing point exactly once.

## 43D

Start with the [2,921,660-point construction](../dim41-45-coupled-exchanges/#43d--a-trade-with-a-pure-direction). Keep its choice of seven pure directions and all 34 added rays. Use the same metric diag(G,3I₃). Apply [gain43.npz](gain43.npz) as follows.

* Delete the 30 rows in `tiny` from the 3,699 individual body points, with the original tiny bodies followed by the additional bodies in [parent43.npz](../dim41-45-tilted-exchanges/parent43.npz).
* Delete the 74 bodies in `remove` from the families in `groups`. Families 19, 20, 68 and 106 lose 3, 6, 40 and 25 points respectively.
* Insert the 116 rows in `rays`. The replay checks every inserted ray against all surviving individual points, every retained member of the 119 families and the other inserted rays.

Separate fits for 12 short dual vectors initially involved many neighbors already at the limiting angle. We kept only the neighbors with appreciable motion, fixed the rest in their original positions and solved again. Several candidates moved the same neighbor. We assigned one variable to each of the 104 distinct neighbors and optimized the 116 directions together.

## 44D

Start with the 17 families in the [D4 section](../dim44-d4-section/) and the [kernel frame](../dim41-45-tilted-exchanges/frame.txt). Family 7, of squared radius 72, is the core. Append the 19 rays of [gain44.npz](gain44.npz) to the outer families and rotate this entire set, leaving the core fixed. We searched near squared-radius-52 bodies, fitted the new rays and the rotation together, and included the obstructing pairs of original points in the final fit.

The [earlier rotation](https://github.com/alexlegeartis/KissingNumbers/tree/fcad47064b5db2695f85beaeec0aae2c003cdb5a/verifications/improved/dim43-45-wider-exchanges) used 17 added rays and reached 4,940,978. For the two extra directions, we tested several starting distances along tangent directions near the radius-52 shells and fitted the candidates against the outer families first. We varied all 19 rays and one shared skew matrix. Scanning the original pairs and adding the near contacts back to the optimization removed the remaining violations. The resulting 813,076 rotated points and 4,127,904 fixed points give **4,940,980**.

Write M = BGBᵀ for the frame metric. With the integer skew matrix K stored in the archive, use the row operator

    A = MK / 10¹⁴,    R = (2I+A)(2I−A)⁻¹.

The identity AM + MAᵀ = 0 implies RMRᵀ = M. Fraction-free elimination certifies positive definiteness of M − 625 AMAᵀ and computes an integer matrix and positive denominator for R. The verifier checks the defining matrix identity. Products within the rotating set are unchanged, so the 19 new rays can be tested against one another and the outer families before rotation. Each rotated ray is also tested against the entire core.

### Original pairs across the rotation

For an outer family of squared radius r, a representative in the normal space for the label difference has squared cost c/27 in the same units. The ambient minimum gives an upper bound (r + c/27)/(2√(72r)) on the original normalized product. The frame calculation checks that this is at most 0.48687 in every case.

For any row x, the displacement under either R or its inverse is at most ‖xA‖ in the metric M. Indeed, R−I = 2A(2I−A)⁻¹ and ‖u(2I±A)‖² = 4‖u‖² + ‖uA‖². If either normalized row has ‖xA‖ ≤ 0.015, apply the rotation or the inverse to that row. For an original product t ≤ 0.485, Cauchy–Schwarz gives a final product at most 0.5. For t > 0.485 the orthogonal component of the other row has length √(1−t²) < 0.875. The component along x contributes at most t. Thus the product is at most 0.48687 + 0.015 × 0.875 = 0.499995.

The verifier rounds down a scaled matrix for the squared displacement bound and includes the maximum error in the quadratic form, using the square of the largest row ℓ₁ norm. It tests all remaining pairs directly. For integer rows x and y with ℓ₁ norms at most u and v, put

    P = floor(S D R M),    F = floor(x P / D),    S = 10⁷,    D = 10⁴.

Entrywise division gives S D x R M yᵀ ≤ D F yᵀ + (u + D − 1)v. The code checks the machine integer bounds and uses binary64 for the last matrix product only after bounding the sum of absolute products below 2⁵³. Each integer product and partial sum is therefore exact. The final comparison includes the entire error allowance and uses arbitrary-precision integers.

### Optional exact GPU filter

The CPU replay above checks the full residual products. The following alternative uses an NVIDIA GPU with signed integer WMMA. Select the architecture for the target device. The example uses an RTX A4000.

```sh
nvcc -arch=sm_86 -O3 -std=c++17 filter44.cu -o filter44
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py 44 --filter44 ./filter44 --workers 8 --cache /tmp/kn-wider
```

[filter44.cu](filter44.cu) screens **2,751,184,332,540** residual pairs. The run leaves **237,426** for the same integer enclosure used on the CPU. The verifier first checks the filter against direct integer multiplication on a test including partial tiles and a product at the cutoff.

Let $B/d=R$ be the exact rotation. Use $s=10^9$ and $h=400000000$. Choose an integer matrix $C$ by rounding $s$ times a Cholesky factor of $M$ and round $BC/d$ to an integer matrix $A_0$. Certify both choices by computing the largest absolute entry $e$ of $d A_0 C^T-s^2 BM$ in integers. For original rows $x,y$ of $\ell_1$ norms at most $u,v$ the error in using $(xA_0)(yC)^T$ for $s^2 x R M y^T$ is at most $uve/d$.

Round $xA_0/h$ and $yC/h$ to integer rows $p,q$. Expanding both rounding errors bounds the extra error by $h^2((\|p\|_1+\|q\|_1)/2+11)$. The verifier subtracts both error bounds from the scaled cutoff, divides by $h^2$ and rounds down. A dot product at or below this integer threshold is safe.

The entries of $p,q$ have absolute value at most 2,000. Split each as $16a+b$ with $|a|\le125$ and $|b|\le8$. The four products of the signed byte parts accumulate in 32-bit integers. Even the sum of absolute contributions is at most $44(16\cdot125+8)^2<2^{31}$. Every pair above the threshold is returned for the final test.

## 45D

Start with the [7,656,010-point witness](../dim41-45-tilted-exchanges/#45d), including its 30 deletions and 35 insertions. In the same metric diag(BGBᵀ,8748), delete the 1,897 bodies specified by `groups` and `remove` in [gain45.npz](gain45.npz) and insert all 2,046 rows of `rays`.

| Family | 5 | 7 | 12 | 13 | 15 | 16 | 17 | 20 | 23 | 32 | 44 | 48 | 52 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Removed | 195 | 25 | 27 | 330 | 25 | 125 | 60 | 85 | 40 | 96 | 420 | 353 | 116 |

The earlier fit placed 133 of 149 candidate directions. For the other 16, we allowed a second layer of neighbors to move. We then fitted all 149 candidates and their 1,897 neighbors jointly, sharing each displaced point across all constraints. The verifier checks the 56 shells, both rounds of deletions, every inserted ray against all surviving points including the 145 inherited individual rays, and all pairs of inserted rays.
