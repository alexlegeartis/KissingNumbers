# Common neighbors at different heights in 49–96D

For the December 30 bounds using the same coefficients, see
[the joint analysis](SYNTHESIS.md). The tables here retain the earlier targets.

**29 December 2026.** We lowered 45 of our [December 27 upper bounds](PROJECTED.md).
The integers in 49D, 72D and 75D are unchanged. The largest decrease is
**46,164,199 in 88D**. The argument applies to every finite set of unit
vectors in real dimension $n$ with pairwise inner products at most $1/2$.

We first grouped common neighbors by their mean height using the
December 27 coefficients. This alone lowered 29 integer bounds. We then
refitted the polynomials with two choices for the numerical search.
One used a single count for all heights and the other split the heights
at the midpoint. For each dimension we kept the best of the three
certificates after evaluating all of them with the same 16 layers.
The [archive](layered_49_96.json.xz) contains only the selected witnesses.

## Bounding the sum over common neighbors

Fix an unordered pair $y,z$ with inner product $t$. A common neighbor $x$ has
$u=x\cdot y,\ v=x\cdot z$ in $[a,1/2]$, with $9/20<a<1/2$.
Its score is $Q(p)$ for

$$
 p=\frac{t-uv}{\sqrt{(1-u^2)(1-v^2)}},\qquad
 p_h(t)=\frac{t-h^2}{1-h^2}.
$$

The [one-layer estimate](BANDS.md#neighbors-near-contact) multiplies the
count limit $m$ by the largest nonnegative score. To score near the
lower endpoint $p_{1/2}$ the two heights must be large. This puts a
stronger limit on how many such scores can occur.

### Bounding the product from the mean height

Use the refinement only on pieces $-1/8\le l\le t\le r\le1/2$.
Set $s=(u+v)/2$ and $w=(u-v)^2/4$. Holding $s$ fixed gives

$$
 p=\frac{t-s^2+w}{\sqrt{(1-s^2)^2-2(1+s^2)w+w^2}} .
$$

Its derivative in $w$ has the sign of
$1-3s^2+t(1+s^2)-(1+t)w$. This is at least
$1/4-5/32-3/3200>0$ since $s\le1/2$, $-1/8\le t\le1/2$
and $w\le1/1600$. Thus $p\ge p_s(t)$.
The original monotonicity bound gives $p\le p_a(t)$. In particular
$s\le b$ implies $p_b(t)\le p\le p_a(t)$. Define

$$
 H_b(t)=\max\big(\{0\}\cup\{Q(p):p_b(t)\le p\le p_a(t)\}\big).
$$

### Counting the largest mean heights

Let $r'$ be the upper end of the original count interval covering the
piece. For $s\ge b$ the squared height along $y+z$ is at least
$2b^2/(1+r')$. Also $|u-v|\le\min(1/2-a,1-2b)$. Hence the
[second projection](BANDS.md#a-second-projection-for-common-neighbors)
still applies, using this new lower height and
$\delta=3\min(1/2-a,1-2b)^2$. The lower bound on each individual
height remains $a$. Denote the resulting count bound by $C_b$.

For $K$ equal layers put $b_j=a+j(1/2-a)/K$, $c_0=m$ and
$c_j=\min(c_{j-1},C_{b_j})$ for $1\le j<K$. Sort the common
neighbors in decreasing order of $s$ and pad with zero scores up to $m$.
A rank greater than
$c_j$ has score at most $H_{b_j}$. With $h=c_{K-1}$ we obtain

$$
 \sum_{x\ {\rm common}} Q(p_x)
 \ \le\ hH_{1/2}(t)+\sum_{j=1}^{K-1}(c_{j-1}-c_j)H_{b_j}(t).
$$

Each group covers a disjoint range of ranks, even if several thresholds
give the same capacity. The argument requires no independence assumption.

### Keeping the pair polynomial in the maximum

Write $f$ for the original pair polynomial. If $h=m$, keep the old
bound. Otherwise the expression after adding $f$ is a convex combination
of the following functions with weights $(c_{j-1}-c_j)/(m-h)$,

$$
 f(t)+h H_{1/2}(t)+(m-h)H_{b_j}(t).
$$

Each function is also bounded by $f+mH_{1/2}$. The checker takes the
smaller of that old bound and a new bound for each group separately.
This avoids exponentially many combinations of endpoints.

For one $H_b$ the candidates are $Q(p_a)$, $Q(p_b)$ and a constant.
The constant is the maximum of zero and all positive stationary
enclosures of $Q$ applicable to the piece. An enclosure on $[L,R]$
can contribute only for $a^2+(1-a^2)L\le t\le b^2+(1-b^2)R$.
Testing overlap on the open piece suffices by continuity of $H_b$
up to either endpoint. At most nine combinations remain per group.
The [checker](bands.py) bounds each combined polynomial by
upward-rounded Bernstein subdivision. It adds
rational constants after converting the polynomial maximum back from
its integer scale. All other terms and the [residual rule](BANDS.md#continuous-comparison-and-integer-rounding)
are unchanged. Skipping any piece where no improvement is needed retains
the original rigorous majorant.

## Fixed coefficients

The [history](../records/UPPER.md#by-dimension) records two steps before
the refit. Both use the [December 27 coefficients](projected_49_96.json.xz).
Splitting the height interval into two equal parts lowers 29 integer bounds.
Using sixteen parts lowers 14 of those bounds again. For example, in
[73D](../records/UPPER.md#73d) the successive integers are
3,491,823,908,852, 3,491,823,908,851 and 3,491,823,908,850.

The two-layer step first reaches the final integer in 52D and 69D.
The sixteen-layer step first reaches it in 73D, 74D and 85D. The refit
improves 40 other dimensions. The [December 29 archive](layered_49_96.json.xz)
stores the final witnesses, all evaluated with sixteen layers.

To reproduce the intermediate bounds from the repository root, run the
following with Python 3.10 or later. The [reader](__main__.py) checks
the input archive. The [evaluator](bands.py) uses rational arithmetic.

~~~sh
python -B -S - <<'PY'
from upper_bounds.__main__ import read_bands
from upper_bounds.bands import evaluate

rows = read_bands(before_layers=True)
print("dimension december_27 two_layers sixteen_layers")
for n in range(49, 97):
    row = rows[str(n)]
    two = evaluate(n, dict(row, layers=2)) // 1
    sixteen = evaluate(n, dict(row, layers=16)) // 1
    print(n, row["upper"], two, sixteen)
PY
~~~

## Comparison with December 27

The decrease here is relative to the preceding release. The
[full table](EXTENDED.md#dimensions-4996) and [CSV](bounds_9_96.csv)
compare these same integers with the certified two-point LP floor.

| n | December 27 | December 29 | Decrease |
|---:|---:|---:|---:|
| 49 | 1,265,670,214 | 1,265,670,214 | 0 |
| 50 | 1,801,911,298 | 1,801,911,296 | 2 |
| 51 | 2,508,696,023 | 2,508,696,021 | 2 |
| 52 | 3,526,519,084 | 3,526,519,083 | 1 |
| 53 | 5,036,790,777 | 5,036,790,681 | 96 |
| 54 | 7,201,272,624 | 7,201,264,529 | 8,095 |
| 55 | 9,869,455,894 | 9,869,443,000 | 12,894 |
| 56 | 13,655,045,833 | 13,655,019,217 | 26,616 |
| 57 | 18,819,931,734 | 18,819,922,868 | 8,866 |
| 58 | 25,826,350,320 | 25,826,345,441 | 4,879 |
| 59 | 36,137,352,666 | 36,137,346,713 | 5,953 |
| 60 | 50,968,606,702 | 50,968,590,653 | 16,049 |
| 61 | 70,203,596,885 | 70,203,569,349 | 27,536 |
| 62 | 96,946,168,825 | 96,946,167,981 | 844 |
| 63 | 135,737,941,640 | 135,737,939,174 | 2,466 |
| 64 | 192,180,520,746 | 192,180,482,184 | 38,562 |
| 65 | 270,626,889,837 | 270,626,860,070 | 29,767 |
| 66 | 369,673,164,123 | 369,673,148,132 | 15,991 |
| 67 | 509,254,696,209 | 509,254,683,126 | 13,083 |
| 68 | 699,389,908,839 | 699,389,881,597 | 27,242 |
| 69 | 966,345,622,331 | 966,345,622,317 | 14 |
| 70 | 1,363,992,540,132 | 1,363,992,538,125 | 2,007 |
| 71 | 1,869,085,044,336 | 1,869,085,043,762 | 574 |
| 72 | 2,545,567,277,226 | 2,545,567,277,226 | 0 |
| 73 | 3,491,823,908,852 | 3,491,823,908,850 | 2 |
| 74 | 4,857,198,210,162 | 4,857,198,210,088 | 74 |
| 75 | 6,852,628,694,261 | 6,852,628,694,261 | 0 |
| 76 | 9,599,206,170,281 | 9,599,206,115,693 | 54,588 |
| 77 | 13,065,886,510,331 | 13,065,886,504,983 | 5,348 |
| 78 | 17,880,787,962,357 | 17,880,787,883,210 | 79,147 |
| 79 | 24,586,524,114,298 | 24,586,523,478,382 | 635,916 |
| 80 | 34,241,475,255,213 | 34,241,474,511,226 | 743,987 |
| 81 | 47,826,839,373,184 | 47,826,829,496,720 | 9,876,464 |
| 82 | 64,793,187,662,273 | 64,793,173,732,458 | 13,929,815 |
| 83 | 87,466,859,848,065 | 87,466,858,579,638 | 1,268,427 |
| 84 | 119,498,870,109,665 | 119,498,868,119,115 | 1,990,550 |
| 85 | 165,533,799,192,909 | 165,533,799,177,018 | 15,891 |
| 86 | 233,244,657,776,127 | 233,244,620,328,777 | 37,447,350 |
| 87 | 326,148,527,737,526 | 326,148,499,309,814 | 28,427,712 |
| 88 | 441,960,861,223,019 | 441,960,815,058,820 | 46,164,199 |
| 89 | 601,597,456,433,449 | 601,597,427,012,275 | 29,421,174 |
| 90 | 826,134,055,117,888 | 826,134,009,232,537 | 45,885,351 |
| 91 | 1,159,312,020,310,525 | 1,159,312,010,651,568 | 9,658,957 |
| 92 | 1,606,750,269,236,043 | 1,606,750,267,078,869 | 2,157,174 |
| 93 | 2,162,213,619,496,517 | 2,162,213,599,478,622 | 20,017,895 |
| 94 | 2,899,670,179,818,553 | 2,899,670,179,669,552 | 149,001 |
| 95 | 3,944,814,957,022,371 | 3,944,814,953,310,056 | 3,712,315 |
| 96 | 5,452,865,596,357,624 | 5,452,865,595,861,910 | 495,714 |

## Replay

Run from the repository root with Python 3.10+ and the standard library.
Adjust the number of workers to suit the machine.

~~~sh
python -B -S -m upper_bounds --jobs 20 --before-layers $(seq 49 96)
python -B -S -m upper_bounds --before-ranks --jobs 20 $(seq 49 96)
python -B -S -m unittest upper_bounds.test_layers upper_bounds.test_bands
~~~

The [reader](__main__.py) checks the SHA-256 digest of the decompressed
archive (`85343938a522dbe14d8b58ea3aa6e8af068fd88ab582ac4293118c786d248dcc`).
Each row uses the [December 27 format](PROJECTED.md#exact-replay)
with an additional field `"layers": 16`. The checker recomputes the bound using
rational arithmetic and requires its floor to equal the stored integer.
The independent [two-point comparison](two_point.py) uses the original
LP data. The [tests](test_layers.py) cover stationary maxima, direct
enumeration of score choices and the projected product inequality.
