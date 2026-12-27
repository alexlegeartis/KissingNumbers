# Upper bounds from adaptive bisectors in dimensions 10 through 23

**27 December 2026.** Each row rules out $N$ unit vectors in real dimension
$n$ with inner products at most $1/2$ between distinct vectors. Any larger
code would have an $N$-point subset. No symmetry, integrality or minimum
number of contacts is assumed. The argument does not establish attainability.

The comparison here is with our last [bisector](BISECTORS.md) and
[coupled](EXTENDED.md) certificates. The [index](adaptive.json) gives
$N$ and the SHA-256 digest of the decompressed data. The degree column
is for the tensor. Each edge polynomial has twice that degree.

| Dimension | Earlier upper | Excluded $N$ | New upper | Decrease | Degree | Certificate |
|---:|---:|---:|---:|---:|---:|---|
| 10 | 548 | 548 | **547** | 1 | 36 | [Data](neighbors_10.json.xz) |
| 11 | 859 | 859 | **858** | 1 | 36 | [Data](neighbors_11.json.xz) |
| 12 | 1,346 | 1,337 | **1,336** | 10 | 40 | [Data](neighbors_12.json.xz) |
| 13 | 2,052 | 2,032 | **2,031** | 21 | 36 | [Data](neighbors_13.json.xz) |
| 14 | 3,153 | 3,103 | **3,102** | 51 | 36 | [Data](neighbors_14.json.xz) |
| 15 | 4,815 | 4,715 | **4,714** | 101 | 36 | [Data](neighbors_15.json.xz) |
| 16 | 7,272 | 7,118 | **7,117** | 155 | 36 | [Data](neighbors_16.json.xz) |
| 17 | 10,950 | 10,825 | **10,824** | 126 | 32 | [Data](neighbors_17.json.xz) |
| 18 | 16,366 | 16,293 | **16,292** | 74 | 32 | [Data](neighbors_18.json.xz) |
| 19 | 24,364 | 24,306 | **24,305** | 59 | 32 | [Data](neighbors_19.json.xz) |
| 20 | 36,125 | 36,099 | **36,098** | 27 | 32 | [Data](neighbors_20.json.xz) |
| 21 | 53,419 | 53,415 | **53,414** | 5 | 32 | [Data](neighbors_21.json.xz) |
| 22 | 80,629 | 80,620 | **80,619** | 10 | 32 | [Data](neighbors_22.json.xz) |
| 23 | 122,076 | 122,066 | **122,065** | 11 | 32 | [Data](neighbors_23.json.xz) |

## Replay

From the repository root, use Python 3.10+ and a C++17 compiler supporting
`__int128`. The first command checks the new files. The second checks the
earlier release. Both reconstruct the matrices and the inequalities locally.
The optional [full-degree check](FAST.md) disables the quintic majorants.

```sh
python -B -S -m upper_bounds --jobs 40 $(seq 10 23)
python -B -S -m upper_bounds --before-transfer --jobs 40 $(seq 10 23)
KISSING_FULL_DEGREE=1 python -B -S -m upper_bounds --jobs 12 10
```

## What transfers from 9D

Start with the exact [coupled three-point inequality](COUPLED.md#the-inequality)
and the 68 [signed bisector prices](BISECTORS.md), including the finite
counts. Add 159 common-neighbor prices, 72 adaptive slopes and 137 finer
bisector prices in that order. All 436 prices are nonnegative. The
[9D certificate](NEIGHBORS.md) also uses two local 8D inequalities.
Here `local` is empty. The proof uses no projected triple inequality
from another dimension.

For an edge $x,y$ write $t=x\cdot y$, $u=x\cdot z$, $v=y\cdot z$,
$w=u+v$, $m=N-2$ and $H_{d,i}(t)=(1-|dt-i|)_+$. Each charge has the form
$H_{d,i}(t) (K(t)-m C(t,u,v))$. The sum of $C$ over the $m$ possible
choices of $z$ is at most the allowance $K(t)$. Thus the mean of each
charge over distinct ordered triples is nonnegative. Symmetrize over the three choices of edge.

### Counts in the complement of an edge

Use $J_e(w)=(1+e(w-1))_+$ and the charges
$H_{64,i}(t)(K_{e,i}-mJ_e(w))$ for $e=16,64,256$ and $-30\le i\le22$.
Put $a=(i-1)/64$, $b=(i+1)/64$, $c=1-1/e$ and $r=n-2$.
As in the [common-neighbor proof](COMMON.md), a point of positive weight
has $c<w\le1$ and $|u-v|\le1-w$. Removing the sum and difference
coordinates leaves a vector in dimension $r$. Set

$$
P=\frac{c^2}{2(1+b)},\quad D=\frac{(1-c)^2}{2(1-b)},\quad
M=\frac12-P+D,\qquad L=1-\frac{1}{2(1+a)}-D.
$$

Residual squared norms lie between $L$ and $1-P$. Distinct residuals
have mutual inner products at most $M$, including when their preimages
have opposite difference coordinates. The [reader](common.py)
recomputes each count on the entire support.

* For $M<0$, at most $r+1$ residuals are possible by affine dependence.
  Nonnegativity of their squared sum also bounds their count by
  $\lfloor 1-(1-P)/M\rfloor$. Use the smaller of these integers.
* For $M\ge0$, $L>0$ and $rM^2<L^2$, normalize the residuals and set
  $q=M/L<1/\sqrt r$, $p=(1+q)/(1+rq)$. The polynomial
  $f(X)=(X-q)(X+p)^2$ has normalized Gegenbauer coefficients

  $$
  f_0=(2p-q)/r-qp^2,\quad f_1=3/(r+2)+p^2-2pq,\quad
  f_2=(r-1)(2p-q)/r,\quad f_3=(r-1)/(r+2).
  $$

  The reader checks $f_0>0$ and $f_j\ge0$ for $j>0$. For $k$ points
  the ordered sum of $f$ is at least $k^2f_0$ and at most $kf(1)$.
  Use $\lfloor f(1)/f_0\rfloor$.
* Otherwise use $m$. In all cases cap the count at $m$. This is valid
  since $0\le J_e\le1$ and avoids extrapolating the cubic bound.

### Adaptive slopes

For $-75\le i\le-4$ put $B=1+(i+1)/128$ and
$j=\min(n,\lfloor B/(1-B)\rfloor)$. Use
$H_{128,i}(t)(j-mJ_e(w))$. The [slope calculation](neighbors.py)
takes the first positive integer $e$ satisfying the following tests.

If $j=n$, require $(1-1/e)^2\ge B$. Positive weight then forces height
above $1/\sqrt2$ along the normalized sum. Projection leaves vectors with
strictly negative mutual products in dimension $n-1$, hence at most $n$.

Otherwise let $k=j+1$ and require $(ke-1)^2>B k(k+1)e^2$.
For $l$ contributing points, Cauchy–Schwarz and the pair cutoff give
$\sum w\le\sqrt{B l(l+1)}$. If $l\le j$ the result follows from $J_e\le1$.
For $l\ge k$ the sum of weights is bounded by the concave function
$F(l)=(1-e)l+e\sqrt{B l(l+1)}$. Since $F(j)\ge j$ and $F(k)<j$,
we have $F(l)\le j$ for every integer $l\ge k$.

### Finer mesh

Use the [signed squared hinges](BISECTORS.md) on $H_{64,i}$ for
$i=-37,\ldots,-1$ (positive sum), $-63,\ldots,4$ (negative sum) and
$1,\ldots,32$ (both differences). Only the positive sum changes its
allowance. For $A=1+t$ and $-1<t\le0$,

$$
\sum_z(w_+^2-A)_+\le \min\{A,-(n-1)t+31/10000\}.
$$

For $t\le-1/n$, the bound $A$ suffices. Otherwise at most $n$ terms are
positive and each is at most $-t$. At most $n-1$ exceed
$\delta=A(1-\sqrt A)^2/(1-t)$. Indeed, those points have sum coordinates
above $\sqrt{(A+\delta)/(2A)}$ and absolute difference coordinates at most
$(1-\sqrt A)/\sqrt{2(1-t)}$. The remaining vectors have strictly negative
mutual products in dimension $n-2$. Finally
$\delta\le t^2/(4(1-t))\le1/(4n(n+1))<31/10000$.

## Exact verification and arithmetic

The [reader](__main__.py) recomputes all support constants and verifies
the positive pivots and nonnegative harmonic coefficients. It rounds the
tensor and edge ordinates upwards to the saved price grid. The [checker](triple.cpp)
verifies the sum of the coupled expression, all symmetrized charges
and $2^{-30}$ is nonpositive on the entire Gram domain. This contradicts
the nonnegative mean. See the [piecewise affine envelopes](BISECTORS.md)
and [common-neighbor interpolation](COMMON.md). A segment can be skipped
when its endpoints have zero weight and it contains no interior knot.

For the larger populations the checker requires each integer price $p$
to satisfy $0\le p\le2^{40}$ and $mp\le2^{53}$. This second bound also
holds for the interpolated price. In the [bisector envelope](bisectors.hpp)
the allowance has magnitude at most 56. Before division by $U^2$, where
$U=2^{32}$, the product of the price numerator and the rounded hinge
expression is bounded in absolute value by
$U^2(57\cdot2^{40}+114\cdot2^{53})<2^{125}$.
In the [common-neighbor envelope](common9.hpp) each count is at most
$m$, the slope is at most 256 and $|w-1|\le3$. The interpolation numerator
is bounded by $3(2+3\cdot256)2^{53}U^2/64<2^{123}$.
The adaptive case has one term, step $U/128$ and allowance at most 48.
Vertex values after division are below $2^{65}$ in magnitude, the two
slopes below $2^{66}$, and their products with widths and degree below
$2^{107}$. The accumulated corrections fit the signed 128-bit bounds
in [the coupled check](EXTENDED.md#verifying-the-coupled-certificates).

## Finding the coefficients

We optimized the matrix factors in a shifted Chebyshev basis with a
successive quadratic program. The separation step searched triples in
angle coordinates, then added unresolved Bernstein boxes and points
at the knots. In particular $u=127/256,\ v=1/2$ gives $w=1-1/256$.
We also searched intersections of the squared hinges. For example
$u=v=(1-2t-\sqrt{5-4t})/2$ solves $(u+t)^2=1+u$.
Restricting to feasible triples on this curve exposed a missed maximum
in 20D. The last steps minimized changes to the factors subject to a
negative target margin. The numerical search is heuristic. The published
files contain the exact rational witnesses and require no optimizer for replay.
