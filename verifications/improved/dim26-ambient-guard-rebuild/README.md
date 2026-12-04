# 26D: 201,214 kissing points by moving exterior guards

**201,214 points**, two more than [Takhanov's 201,212-point construction](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2).

The final exchange retains all 9,028 added integral rows, 192,046 old Leech roots, and 27 of the old rational points. It replaces 77 rational points in Takhanov's central 10-flat **and 34 Leech roots outside that flat** by 113 ambient directions. It does not merely repack the old central section.

The search first found two 201,213-point arrangements by moving exterior blockers and the central code together. A tangent-space linear program made the changed pairs strictly legal, allowing exact normalized integer directions. We then selected compatible points across both arrangements, their tail reversals, and the original stock, yielding the further one-point gain. [Precursor A](data/exchange_201213_a.npz) replaces 143 directions by 144. [Precursor B](data/exchange_201213_b.npz) replaces 162 by 163.

## Exact coordinates and replay

[data/exchange.npz](data/exchange.npz) stores the indices of the 111 omitted rows and 113 new integer direction vectors. Each nonzero vector `v` represents the unit point obtained by dividing `v` by its Euclidean length. Untouched rows are reconstructed from the [pinned upstream data](https://raw.githubusercontent.com/k-nic/KissingNumbers/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d26_certificate.npz), archived byte-for-byte as [data/takhanov26.npz](data/takhanov26.npz). The data order is the lexicographically sorted retained Leech shell followed by Takhanov's added integer bank and rational bank.

Run the full replay from the repository root with NumPy and BLAS threads budgeted according to [AGENTS.md](../../../AGENTS.md).

```sh
taskset -c 0-15 env OPENBLAS_NUM_THREADS=8 python \
  verifications/improved/dim26-ambient-guard-rebuild/verify.py --full
```

The [full replay](verification.json) checks all **20,243,436,291** unordered pairs. If a retained numerator `u` has squared norm `128*d*d`, the test for an added ray `v` is exactly `dot(u,v) <= isqrt(32*d*d*dot(v,v))`. The two-ray test compares squared integer dot products with the product of squared norms, after checking the sign. Retained integer products are exact in binary32 since all partial sums are bounded in magnitude by 128. All pairs involving retained noninteger rows are checked in integer arithmetic. The optional `--export PATH` writes all coordinate banks and `--earlier a` or `--earlier b` checks a precursor. Omitting `--full` checks just the exchange against the pinned source.

[final.py](final.py) supplies the exact changed-pair replay to the repository registry.
