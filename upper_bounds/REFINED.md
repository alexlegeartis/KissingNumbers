# Refined coupled upper bounds in dimensions 25 through 48

For the December 30 bounds using the same coefficients, see
[the joint analysis](SYNTHESIS.md). The tables here retain the earlier targets.

**27 December 2026.** The [new certificates](refined.json) improve all 24
bounds in the [preceding coupled release](extension.json). For each $n$ we
exclude $N$ unit vectors in $\mathbb R^n$ whose inner products on distinct pairs
are at most $1/2$. Every larger configuration would contain such a subset.
These are unrestricted upper bounds. Attainment and optimality remain open.

All 24 witnesses have tensor degree 36 and edge degree 72. Decreases below are
measured from the preceding release. The [main table](../README.md#unrestricted-records) uses its own
dated comparison.

| Dimension | Earlier upper | Excluded $N$ | New upper | Decrease | Certificate |
|---:|---:|---:|---:|---:|---|
| 25 | 264,261 | 264,258 | **264,257** | 4 | [Data](refined_25.json.xz) |
| 26 | 366,076 | 366,057 | **366,056** | 20 | [Data](refined_26.json.xz) |
| 27 | 519,755 | 519,749 | **519,748** | 7 | [Data](refined_27.json.xz) |
| 28 | 749,112 | 749,103 | **749,102** | 10 | [Data](refined_28.json.xz) |
| 29 | 1,072,947 | 1,072,937 | **1,072,936** | 11 | [Data](refined_29.json.xz) |
| 30 | 1,534,649 | 1,534,632 | **1,534,631** | 18 | [Data](refined_30.json.xz) |
| 31 | 2,209,188 | 2,209,176 | **2,209,175** | 13 | [Data](refined_31.json.xz) |
| 32 | 3,156,552 | 3,156,518 | **3,156,517** | 35 | [Data](refined_32.json.xz) |
| 33 | 4,486,251 | 4,486,197 | **4,486,196** | 55 | [Data](refined_33.json.xz) |
| 34 | 6,401,588 | 6,401,119 | **6,401,118** | 470 | [Data](refined_34.json.xz) |
| 35 | 9,108,609 | 9,108,360 | **9,108,359** | 250 | [Data](refined_35.json.xz) |
| 36 | 12,912,796 | 12,912,107 | **12,912,106** | 690 | [Data](refined_36.json.xz) |
| 37 | 18,295,395 | 18,292,871 | **18,292,870** | 2,525 | [Data](refined_37.json.xz) |
| 38 | 26,045,031 | 26,041,732 | **26,041,731** | 3,300 | [Data](refined_38.json.xz) |
| 39 | 37,256,616 | 37,253,747 | **37,253,746** | 2,870 | [Data](refined_39.json.xz) |
| 40 | 53,015,686 | 53,013,287 | **53,013,286** | 2,400 | [Data](refined_40.json.xz) |
| 41 | 75,153,373 | 75,150,849 | **75,150,848** | 2,525 | [Data](refined_41.json.xz) |
| 42 | 106,242,035 | 106,220,636 | **106,220,635** | 21,400 | [Data](refined_42.json.xz) |
| 43 | 150,947,410 | 150,915,411 | **150,915,410** | 32,000 | [Data](refined_43.json.xz) |
| 44 | 212,786,746 | 212,696,747 | **212,696,746** | 90,000 | [Data](refined_44.json.xz) |
| 45 | 305,045,000 | 304,894,001 | **304,894,000** | 151,000 | [Data](refined_45.json.xz) |
| 46 | 429,008,107 | 428,863,108 | **428,863,107** | 145,000 | [Data](refined_46.json.xz) |
| 47 | 598,589,566 | 598,416,567 | **598,416,566** | 173,000 | [Data](refined_47.json.xz) |
| 48 | 834,573,813 | 834,570,814 | **834,570,813** | 3,000 | [Data](refined_48.json.xz) |

## Replay both releases

Use Python 3.10+ and a C++17 compiler supporting `__int128`. The following
commands run offline from the repository root. Choose a job count that fits
the host.

```sh
python -B -S -m upper_bounds --before-ranks --jobs 40 $(seq 25 48)
python -B -S -m upper_bounds --before-refinement --jobs 40 $(seq 25 48)
```

The index records the excluded cardinalities and SHA-256 digests of the
decompressed JSON. The checker requires a strict decrease in each row.
It applies the [coupled inequality](COUPLED.md#the-inequality) to the
positive definite blocks and nonnegative pair coefficients. All input
denominators are $2^{232}$. The [exact conversion](coupled.py)
includes a positive margin $2^{-30}$. The [integer checker](triple.cpp)
bounds the resulting polynomial on the full Gram domain by subdivision,
with optional [verified degree reduction](FAST.md). No bisector prices
or additional assumptions about the code are used in these 24 proofs.

## Numerical search

The [optional optimizer](refine_edges.py) uses the same factor updates
and regularized minimax solver as the [9D search](refine_9.py).
The change of basis and local maximization matter at these cardinalities.

1. Recover each block from the exact published upper triangle. Write
   $y=(4t+1)/3$ and expand powers of $t$ in either $T_j(y)$ or
   $P_j^{(0,k)}(y)$ for projected degree $k$. The latter basis incorporates
   the factor $(1+t)^k$ in the Jacobi weight. Apply the rational change of
   basis by integer matrix multiplication. Factor at 200 decimal digits
   before converting the factors to binary64. Ordinary binary64
   eigendecomposition of the transformed matrix produced spurious positive
   sample values even for the verified 32D input.
2. With $m=N-1$, write the numerical objective as
   $F=S+B+(D+\sum b_i-S)/m$. Here $S$ is the symmetrized off-diagonal
   kernel, $D$ the average diagonal and $B$ the average pair polynomial.
   Use $m^2 F$ divided by a clipped derivative with respect to $1/m$ and
   a dimension-dependent scale. Pair and factor increments have separate
   scales. Whiten the weighted basis on an angular grid and rotate factor
   columns by an orthogonal matrix. Update seven columns in each of the
   first twelve blocks and keep the remaining columns.
3. Search over $t=-\cos(\pi z)$ for each edge. In sorted angular coordinates
   the constraints are $0\le a\le b\le c\le2/3$, $a+b+c\ge1$ and
   $b+c-a\le1$. The [peak finder](edge_search.cpp) follows projected
   gradient steps by damped Newton steps on this polytope. Keep the peaks
   with the largest violations and the constraints with the largest dual
   weights. Recheck on a finer grid.
4. Convert factors back to dyadic monomial Gram matrices. When exact
   subdivision reports an unresolved cell at depth 90, use its center
   to seed the next search. An unresolved box alone proves nothing about
   feasibility. Only a successful independent replay permits saving a file.

For a short search on Linux, install NumPy and SciPy in the working Python
environment. The example asks for a decrease of one from the preceding
25D release. The output path must be new.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python -B -m upper_bounds.refine_edges 25 --gain 1 --threads 4 --out trial-25.json.xz
python -B -m unittest upper_bounds.test_refine_edges
```

On a shared AMD EPYC 7543 host the example took 18.1 seconds. Changing
the dimension to 32 or 48 and using a fresh output path took 13.1 and
25.1 seconds respectively. All three trials ran concurrently. These
times include compilation and exact replay for a gain of one. In 48D
the first negative grid maximum led to an unresolved box near
$(-0.34302,-0.34301,-0.34301)$. One further update closed that check.

Use `--from-refined` to start at the new bound. Adjust `--degree`, `--basis`,
`--step`, `--steps` and `--margin` for a larger search. A failed trial
leaves the bound unchanged. The table retains the best verified output
from multiple searches, including restarts and additional samples from
failed checks. The example illustrates one search and does not regenerate
the full table. Floating-point trajectories can vary with the hardware
and numerical libraries. Exact replay uses only the saved certificates.
