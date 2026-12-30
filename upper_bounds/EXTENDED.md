# Unrestricted upper bounds through 96 dimensions

**30 December 2026.** The checker verifies 87 upper bounds. It assumes
unit vectors and inner products at most $1/2$ between distinct vectors.
Every number below is an integer upper bound, with no symmetry assumption.
The [December 30 analysis](SYNTHESIS.md) lowers six entries with fixed
matrices and 37 with shared counts. The [comparison with one Pfender
function](PFENDER.md) covers every entry.
The [CSV file](bounds_9_96.csv) includes all 87 requested dimensions.
It uses Kremer in 9D and 10D, Gu in 11D and 12D, the 25 December bounds from 13D through
48D and the pure two-point LP floor thereafter. The first table below
also isolates the changes since the first coupled 48D release at 834,580,000.

- **9D**. The [projected neighborhood certificate](NEIGHBORS.md) excludes
  361 and lowers the [earlier upper bound](COMMON.md) to 360.
- **10–23D**. The [adaptive bisector certificates](ADAPTIVE.md) improve
  each of the previous fourteen upper bounds.
- **25–48D**. The [refined coupled certificates](REFINED.md) with the
  [six smaller targets](reused_25_48.json) improve the
  [25 December comparison](../README.md#unrestricted-records).
- **49–96D**. [Nested cap counts](SYNTHESIS.md#nested-cap-counts) lower 37 of the
  [December 29 bounds](LAYERS.md) with the same polynomials. All 48 rows beat
  the best pure two-point polynomial bound
  over all degrees. The [MIT comparison table](https://dspace.mit.edu/entities/product/ad2b4535-57ab-43dc-8b6e-6a18c4001c0d)
  ends at 48. We make no claim of an exhaustive priority comparison.

## Dimensions 9–48

The starting column uses our [previous certificates](certificates.json)
where available, [Kremer](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds/wave5) in 9–10D,
[Gu](https://doi.org/10.5281/zenodo.25225801) in 11–12D and the dated comparison for 13–15D, 17D and 18D.
Each entry in the [refinement index](refined.json), [adaptive index](adaptive.json), [bisector index](bisectors.json) or [coupled index](extension.json)
gives the **excluded cardinality** $N$, the file and a SHA-256 digest of its
decompressed bytes. For 41D, 42D and 45–48D use $N$ from
[the replacement index](reused_25_48.json) with the same matrices.
Taking subsets gives $\tau(n)\le N-1$.

| n | Starting upper | Current upper | Decrease |
|---:|---:|---:|---:|
| 9 | 361 | 360 | 1 |
| 10 | 550 | 547 | 3 |
| 11 | 865 | 858 | 7 |
| 12 | 1,347 | 1,336 | 11 |
| 13 | 2,062 | 2,031 | 31 |
| 14 | 3,172 | 3,102 | 70 |
| 15 | 4,851 | 4,714 | 137 |
| 16 | 7,311 | 7,117 | 194 |
| 17 | 10,951 | 10,824 | 127 |
| 18 | 16,368 | 16,292 | 76 |
| 19 | 24,365 | 24,305 | 60 |
| 20 | 36,127 | 36,098 | 29 |
| 21 | 53,421 | 53,414 | 7 |
| 22 | 80,633 | 80,619 | 14 |
| 23 | 122,083 | 122,065 | 18 |
| 25 | 264,266 | 264,257 | 9 |
| 26 | 366,088 | 366,056 | 32 |
| 27 | 519,757 | 519,748 | 9 |
| 28 | 749,119 | 749,102 | 17 |
| 29 | 1,072,948 | 1,072,936 | 12 |
| 30 | 1,534,666 | 1,534,631 | 35 |
| 31 | 2,209,202 | 2,209,175 | 27 |
| 32 | 3,156,565 | 3,156,517 | 48 |
| 33 | 4,486,364 | 4,486,196 | 168 |
| 34 | 6,402,491 | 6,401,118 | 1,373 |
| 35 | 9,108,879 | 9,108,359 | 520 |
| 36 | 12,913,680 | 12,912,106 | 1,574 |
| 37 | 18,298,795 | 18,292,870 | 5,925 |
| 38 | 26,046,144 | 26,041,731 | 4,413 |
| 39 | 37,260,066 | 37,253,746 | 6,320 |
| 40 | 53,027,000 | 53,013,286 | 13,714 |
| 41 | 75,154,500 | 75,150,845 | 3,655 |
| 42 | 106,250,000 | 106,220,632 | 29,368 |
| 43 | 150,960,000 | 150,915,410 | 44,590 |
| 44 | 212,930,000 | 212,696,746 | 233,254 |
| 45 | 305,205,000 | 304,893,999 | 311,001 |
| 46 | 429,330,000 | 428,863,104 | 466,896 |
| 47 | 598,700,000 | 598,416,563 | 283,437 |
| 48 | 834,580,000 | 834,569,616 | 10,384 |

### Verifying the coupled certificates

For 10–23D also include the [adaptive terms](ADAPTIVE.md).
Use the [coupled inequality](COUPLED.md#the-inequality) with the dimension
and $N$ of the row and $d$ equal to the number of blocks minus one.
There are $d+1$ positive definite matrices in monomial coordinates.
All their entries and the $2d$ nonnegative pair coefficients have common
denominator $2^{232}$. The strict margin is $2^{-30}$ per distinct ordered
triple. The [reader](coupled.py) reconstructs the diagonal and rounds
the Bernstein coefficients upward before subdivision.

The [integer checker](triple.cpp) supports $d\le52$. With
$L=d\,2^{32}<2^{38}$ the scaled determinant intermediates have magnitude
at most $10dL^3<2^{124}$. Edge ordinates below $2^{114}$ in absolute value
give a product below $4\cdot2^{114}\cdot26^2<2^{126}$ in the curvature
correction. For $d\ge2$ its quotient is at most
$4\cdot2^{114} d^2/(4(d-1))$ before rounding up. The sum of the tensor
and three corrected edge terms fits signed 128 bits. The optional 64-bit
path requires tensor magnitudes below $2^{61}$, which midpoint subdivision
preserves. The short sign test also checks each correction is below
$2^{60}$ in magnitude. The determinant test retains the wider arithmetic.

For discovery we rewrote the projected kernels in the Chebyshev basis
on $[-1,1/2]$. In projected degree zero one can center the sum over
neighbors at a prescribed vector by subtracting that vector divided
by $N-1$ from every feature. We optimized the matrix factors and
harmonic coefficients by successive quadratic programs, and used
linear programming with fixed blocks. We refined local maxima of the
triangle polynomial and added constraints near unresolved Bernstein
boxes, including the thin regions beside the contact face. Each file
stores the final rounded matrices with a small diagonal correction.
Replay checks their positive pivots and the entire continuous domain.

## Dimensions 49–96

The first numerical column is the certified floor of the infimum of
$f(1)/f_0$ over Delsarte polynomials with nonnegative Gegenbauer
coefficients, $f_0>0$ and $f\le0$ on $[-1,1/2]$. The [proof](BANDS.md)
derives the floor from the [original archive](bands_49_96.json.xz)
and the [rank argument](SYNTHESIS.md) uses the [December 29 polynomials](layered_49_96.json.xz)
with the [current layer counts](ranked_49_96.json).
The largest relative reduction from the LP floor
is **3.423623% in 89D**. The largest absolute decrease is in **91D**.
In 72D the result also lowers the [bound reported in October](../records/UPPER_SOURCES.md#october-72d-bound)
of 2,545,610,861,876 by **43,584,654**.

| n | Two-point LP floor | Current upper | Decrease |
|---:|---:|---:|---:|
| 49 | 1,266,000,146 | 1,265,670,214 | 329,932 |
| 50 | 1,801,914,444 | 1,801,911,296 | 3,148 |
| 51 | 2,508,698,400 | 2,508,696,021 | 2,379 |
| 52 | 3,526,592,975 | 3,526,519,083 | 73,892 |
| 53 | 5,037,931,328 | 5,036,790,681 | 1,140,647 |
| 54 | 7,208,886,031 | 7,201,264,529 | 7,621,502 |
| 55 | 9,994,015,688 | 9,869,442,999 | 124,572,689 |
| 56 | 13,890,134,640 | 13,655,019,216 | 235,115,424 |
| 57 | 18,892,931,453 | 18,819,922,868 | 73,008,585 |
| 58 | 25,902,451,228 | 25,826,345,441 | 76,105,787 |
| 59 | 36,226,627,636 | 36,137,346,713 | 89,280,923 |
| 60 | 51,003,168,537 | 50,968,590,651 | 34,577,886 |
| 61 | 70,233,864,561 | 70,203,569,331 | 30,295,230 |
| 62 | 96,960,846,254 | 96,946,167,980 | 14,678,274 |
| 63 | 135,764,403,104 | 135,737,939,173 | 26,463,931 |
| 64 | 192,262,501,350 | 192,180,482,183 | 82,019,167 |
| 65 | 270,809,537,041 | 270,626,858,121 | 182,678,920 |
| 66 | 375,034,798,318 | 369,673,148,132 | 5,361,650,186 |
| 67 | 519,917,479,617 | 509,254,682,365 | 10,662,797,252 |
| 68 | 704,998,128,824 | 699,389,877,109 | 5,608,251,715 |
| 69 | 972,378,142,553 | 966,345,622,307 | 6,032,520,246 |
| 70 | 1,364,063,600,860 | 1,363,992,538,089 | 71,062,771 |
| 71 | 1,869,091,941,986 | 1,869,085,043,760 | 6,898,226 |
| 72 | 2,545,617,287,927 | 2,545,567,277,222 | 50,010,705 |
| 73 | 3,491,984,930,941 | 3,491,823,908,741 | 161,022,200 |
| 74 | 4,857,481,386,490 | 4,857,198,210,079 | 283,176,411 |
| 75 | 6,852,831,275,159 | 6,852,628,694,209 | 202,580,950 |
| 76 | 9,610,490,960,822 | 9,599,206,115,675 | 11,284,845,147 |
| 77 | 13,271,027,619,478 | 13,065,886,504,921 | 205,141,114,557 |
| 78 | 18,391,454,457,794 | 17,880,787,883,210 | 510,666,574,584 |
| 79 | 24,995,537,246,149 | 24,586,523,478,249 | 409,013,767,900 |
| 80 | 34,701,084,083,393 | 34,241,474,271,440 | 459,609,811,953 |
| 81 | 47,837,146,276,863 | 47,826,828,721,925 | 10,317,554,938 |
| 82 | 64,804,865,871,430 | 64,793,173,597,336 | 11,692,274,094 |
| 83 | 87,473,564,463,012 | 87,466,858,578,649 | 6,705,884,363 |
| 84 | 119,511,470,125,888 | 119,498,868,114,331 | 12,602,011,557 |
| 85 | 165,558,040,629,679 | 165,533,799,118,582 | 24,241,511,097 |
| 86 | 233,333,161,506,162 | 233,244,617,772,573 | 88,543,733,589 |
| 87 | 326,733,249,278,277 | 326,148,499,306,766 | 584,749,971,511 |
| 88 | 448,985,879,580,729 | 441,960,815,024,297 | 7,025,064,556,432 |
| 89 | 622,923,974,705,339 | 601,597,407,418,662 | 21,326,567,286,677 |
| 90 | 850,500,547,811,701 | 826,133,989,954,386 | 24,366,557,857,315 |
| 91 | 1,183,941,484,995,850 | 1,159,312,004,632,999 | 24,629,480,362,851 |
| 92 | 1,606,771,678,994,076 | 1,606,750,267,076,411 | 21,411,917,665 |
| 93 | 2,162,236,507,977,720 | 2,162,213,599,478,124 | 22,908,499,596 |
| 94 | 2,899,676,456,438,364 | 2,899,670,179,653,557 | 6,276,784,807 |
| 95 | 3,944,898,201,387,178 | 3,944,814,953,165,814 | 83,248,221,364 |
| 96 | 5,452,873,172,126,473 | 5,452,865,595,710,216 | 7,576,416,257 |

## Replay

From the repository root, the first command verifies three selected
dimensions, the second checks all 87 entries in the CSV. The last
reproduces the previous 30 results. High dimensions require only the Python standard library.
The other rows use a temporary C++17 executable with signed 128-bit integers.
The [fast replay guide](FAST.md) gives the full 9–96D command with the
optional 24D control and explains the exact degree reduction.

```sh
python -B -S -m upper_bounds 18 48 72
python -B -S -m upper_bounds --jobs 40
python -B -S -m upper_bounds --legacy
```
