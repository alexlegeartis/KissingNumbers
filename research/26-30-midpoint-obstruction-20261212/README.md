# No single Leech contact-midpoint insertion in four Takhanov configurations

Fix every point of the specified Takhanov configuration. For any two minimal Leech vectors with kissing angle 60°, take their midpoint in the first 24 coordinates and complete it to the original length using **any real vector** in the remaining coordinates. In 26D, 27D, 29D and 30D, every such addition violates at least one angle constraint.

The [replay](verify.py) considers all contact pairs, including edges between different frames. The conclusion applies to these four fixed witnesses. It leaves open coordinated replacements, moving existing points and additions with other projections. It supplies no upper bound on the kissing number.

| Dimension | Fixed points | Deleted Leech vectors | Candidate edges | Contradictory bounds | Full rank | Box proof | Guard proof |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 26 | 201,236 | 4,566 | 383,949 | 309,168 | 73,894 | 422 | 465 |
| 27 | 210,108 | 13,248 | 2,966,566 | 2,779,840 | 171,558 | 15,168 | 0 |
| 29 | 232,392 | 32,240 | 16,882,472 | 16,425,010 | 413,066 | 44,396 | 0 |
| 30 | 249,300 | 47,164 | 35,563,810 | 34,884,476 | 637,201 | 42,133 | 0 |

All **55,796,797** candidate edges were excluded. The [recorded results](verification.json) include the number of boxes visited. The CPU and GPU replays agreed in 26D and 27D. The full 29D and 30D runs used the GPU.

## Why the test covers continuous tails

Use squared norm 128, so the product bound is 64. Write u and v for the two Leech endpoints, m = (u + v)/2 and t for the extra coordinates. Since u · v = 64, m has squared norm 96 and t must have squared norm 32. Each endpoint has product 96 with m. Both must therefore have been deleted. The checker rebuilds the [Leech shell](../../common/leech.py), removes the retained equator and enumerates each remaining unordered contact pair once.

For an integral point (x,y) in the configuration, feasibility requires

\[
y\cdot t\le h_y=64-\max_{x:(x,y)\ \mathrm{present}} x\cdot m.
\]

The checker groups all nonzero tails y. The dot products use binary32 matrix multiplication. Both factors have small integral entries and the sum of absolute products is at most 128 by Cauchy–Schwarz. Every partial sum is exact. The CPU and optional CUDA paths compute the same integer maxima.

The [integer checker](boxes.cpp) first looks for opposite tails with \(h_y+h_{-y}<0\). If both bounds are zero, y · t must vanish. Rank equal to the tail dimension modulo 101 implies full real rank, forcing t = 0. A smaller rank falls through to the next test.

For remaining cases, the checker starts from the closed box [−6,6] in every coordinate. It bounds squared length by summing the coordinatewise minima and maxima of the square. A box is discarded if its interval misses 32 or the minimum of any linear form exceeds the allowed bound. Otherwise the checker bisects a longest side into two closed intervals. Endpoints are integers in units of 1/256. Reaching this resolution without exclusion returns an unresolved case. No sampling or rounding of t is involved.

In 26D the integral constraints leave 465 cases. For an integer ray (a,b) normalized to length √128, even the smallest possible product is too large whenever

\[
m\cdot a>\sqrt{32(\|a\|^2+\|b\|^2)}+\sqrt{32\|b\|^2}.
\]

The checker rounds each radical upward using its integer square root plus one. It finds such a blocking ray in every remaining case. Any unresolved case stops the replay with the corresponding midpoint.

## Inputs and replay

The 27D [coordinate file](../dim27_discrete_20261121/data/d27_coordinates.npz) is already in this repository. For 26D, 29D and 30D use [Takhanov’s version 0.3 certificates](https://github.com/k-nic/KissingNumbers/tree/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates), one NPZ file from each dimension directory. Put the three files together in a local directory. The script checks the hashes against the pinned values before loading. See also the [source manifest](https://github.com/k-nic/KissingNumbers/blob/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates/SHA256SUMS.txt).

From the repository root with Python, NumPy and a C++17 compiler on Linux, the following command checks 27D without a download.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B research/26-30-midpoint-obstruction-20261212/verify.py 27
```

For all four dimensions with CuPy and CUDA, run

```sh
OPENBLAS_NUM_THREADS=1 python3 -B research/26-30-midpoint-obstruction-20261212/verify.py --data /path/to/npz-files --cuda
```

Omit `--cuda` for the slower CPU path. The script sends progress to standard error and JSON results to standard output.
