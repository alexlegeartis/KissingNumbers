# A certificate for $\tau(9)\le 360$

**27 December 2026.** The [witness](neighbors_9.json.xz) excludes 361
unit vectors in $\mathbb R^9$ with all distinct inner products at most $1/2$.
Taking subsets excludes every larger size. The [earlier proof](COMMON.md)
gave 361. The existence of a 360-point code remains undecided by this argument.

Run these commands from the repository root with Python 3.10+ and a C++17
compiler supporting `__int128`. The second run keeps the full degree everywhere.

```sh
python -B -S -m upper_bounds --jobs 12 9
KISSING_FULL_DEGREE=1 python -B -S -m upper_bounds --jobs 12 9
```

Both runs first check two degree-11 polynomial inequalities in dimension
eight. The 9D check uses a degree-32 tensor, a degree-64 edge polynomial
and 438 nonnegative prices. The optional [quintic majorants](FAST.md)
give 471,685 global boxes. The full-degree run visits 432,486. The two
local checks visit 6,605 and 4,421 boxes in either run.

## Why a neighborhood gives a constraint on triples

Fix a code point $x$. Independently retain each other point $y$ with probability

$$
g_e(u)=(1+e(u-1/2))_+,\qquad u=x\cdot y,\qquad e\in\{96,256\}.
$$

Apply the argument separately for each $e$. A retained point has
$a=1/2-1/e<u\le1/2$. Remove its component along $x$ and normalize.
For $v=x\cdot z$ and $t=y\cdot z$, the resulting pair product is

$$
p=\frac{t-uv}{\sqrt{(1-u^2)(1-v^2)}}\le s=\frac{1/2-a^2}{1-a^2}.
$$

It increases with $t$. Its derivative in $u$ has the sign of $tu-v<0$,
and similarly in $v$. Thus the projections are distinct and form a code
in $\mathbb R^8$ with cutoff $s<3/8$. No neighborhood size is assumed.

### The two 8D inequalities

Each block in `local` contains upper triangles $Y_k$ for $0\le k\le11$,
of order $12-k$. Append the stored `bias` column and row to $Y_0$.
Divide every matrix by the last bias entry, so the bottom-right entry
is 1. Write $b$ for the remaining part of that normalized column.
All matrices, including the enlarged one, pass the exact positive pivot
test in [kernel.py](kernel.py).

Let $m_k(p)=(1,p,\ldots,p^{11-k})^T$ and
$Z_k(p,q)=m_k(p)^T Y_k m_k(q)$, using the normalized principal blocks.
For a root and two neighbors in the projected code, let $p,q$ be the
two products at the root and $r$ the remaining product. Put

$$
W(p,q,r)=\sum_{k=0}^{11}Z_k(p,q)Q_k(p,q,r),
\qquad S=\operatorname{sym} W,
$$

where symmetrization averages over the three choices of root. Here $Q_k$
is the [rooted harmonic kernel](COUPLED.md) in ambient dimension eight.
It is the normalized degree-$k$ Gegenbauer polynomial in seven dimensions
at $(r-pq)/h$, multiplied by $h^k$, with $h^2=(1-p^2)(1-q^2)$.
The polynomial recurrence covers zeros of $h$. In particular
$Q_k(p,p,1)=(1-p^2)^k$. Define

$$
D_e(p)=2b^T m_0(p)+\sum_{k=0}^{11}(1-p^2)^k Z_k(p,p).
$$

For each root, the addition theorem gives positive semidefinite matrices
of $Q_k$ on its neighbors. Multiplication entrywise by $Z_k$ preserves
positive semidefiniteness. In degree zero include the extra constant
vector. The squared sum now includes 1 at the root and twice the bias
pairing with each neighbor. Sum over roots in the retained code $Y$.
Separating the diagonal and using ordered pairs and triples gives

$$
0\le |Y|+\sum_{i\ne j}D_e(p_{ij})+
\sum_{i,j,k\ {\rm distinct}}S(p_{ij},p_{ik},p_{jk}).
$$

The [local replay](neighbors.py) proves $S\le0$ on the entire Gram
domain with pair products in $[-1,\lceil 2^{21}s\rceil/2^{21}]$.
Consequently the first two terms alone have nonnegative sum, including
for empty and singleton neighborhoods.

Take expectations over independent retention. Sum over $x$ and divide by
$N(N-1)$, where $N=361$. Equivalently, on uniformly random ordered distinct
triples the following expression has nonnegative mean for each $e$.

$$
C_e(t,u,v)=g_e(t)+(N-2)g_e(u)g_e(v)D_e(p).
$$

The first term uses relabeling of a random edge. The second term is defined
as zero if either weight vanishes. The proof uses information on four
original points, while the final sign check uses only three variables.

## Two refinements of the bisector bounds

Keep the 68 [signed bisector prices](BISECTORS.md) and 159
[common-neighbor prices](COMMON.md). For fixed endpoints with product
$t$, put $L=1+t$ and $w=u+v$ for each of the $N-2$ other points.

**Adaptive slopes.** For $i=-75,\ldots,-4$ use the hat
$(1-|128t-i|)_+$. On its support $L\le B=1+(i+1)/128$. Set
$j=\min(9,\lfloor B/(1-B)\rfloor)$. We bound the sum of
$J_e(w)=(1+e(w-1))_+$ by $j$.

* For $j=9$, choose $1-1/e\ge\sqrt B$. The points of positive weight
  have height greater than $1/\sqrt2$ along the normalized sum. There
  are at most nine by the obtuse projection argument in [BISECTORS.md](BISECTORS.md).
* Otherwise put $k=j+1$. Choose $e$ with
  $(ke-1)^2>B k(k+1)e^2$. If $m\le j$ terms contribute the claim follows
  from $J_e\le1$. For $m\ge k$, the squared norm of the sum of the $m$
  points is at most $m(m+1)/2$. Cauchy–Schwarz bounds the sum of their
  $w$ by $\sqrt{Bm(m+1)}$. Hence the weighted sum is at most
  $f(m)=(1-e)m+e\sqrt{Bm(m+1)}$. This function is concave on $[0,\infty)$,
  $f(j)\ge j$ by the choice of $j$, and $f(k)<j$ by the choice of $e$.
  Thus $f(m)\le j$ for every integer $m\ge k$.

Each new hat multiplies $j-(N-2)J_e(w)$. The replay derives the slopes
and counts by integer and rational comparisons.

**Finer bisectors.** Use the same signed squared hinges on hats centered
at $i/64$ for $i=-37,\ldots,-1$ (sum), $-63,\ldots,4$ (negative sum)
and $1,\ldots,32$ (both differences). For the positive sum use the allowance

$$
\sum_z (w_+^2-L)_+\le \min(L,-8t+31/10000).
$$

For $t\le-1/9$ the old bound $L$ suffices. For $-1/9<t<0$, at most
nine terms are positive and each is at most $-t$. At most eight exceed
$\delta=L(1-\sqrt L)^2/(1-t)$. Indeed, project those points orthogonally
to the complement of the two endpoints. Their sum coordinates before
projection exceed $\sqrt{(L+\delta)/(2L)}$ and the absolute difference
coordinates are bounded by $(1-\sqrt L)/\sqrt{2(1-t)}$, since
$|u-v|\le1-w$. Thus the seven-dimensional residuals have strictly
negative mutual products and there are at most eight. Finally

$$
\delta=\left(\frac{\sqrt L}{1+\sqrt L}\right)^2\frac{t^2}{1-t}
\le1/360<31/10000.
$$

At $t=0$ the positive hinge vanishes.

## Exact global sign check

Start with $F$ from the [coupled proof](COUPLED.md). Add the old charges,
the two refinements and the two $C_e$, each symmetrized over the three
edges and multiplied by its own nonnegative price. All contributions have
nonnegative mean. The [checker](triple.cpp) proves that their sum plus
$2^{-30}$ is nonpositive on every valid triple, a contradiction.

The stored price order is 227 old terms, 72 adaptive hats, 137 fine
bisectors, then the two local terms in increasing $e$. Each integer is
$2^{45}$ times one third of the price. The global blocks use denominator
$2^{232}$. The driver checks the SHA-256 digest of the decompressed data
and reconstructs all polynomials and allowances.

* [Bisectors](bisectors.hpp) and [common counts](common9.hpp)
  use the same affine bounds as before, now also at the finer knots.
  Either branch of the minimum is an upper bound on the positive support.
* [Projected energies](projected9.hpp) use the chord of each single
  convex ramp. In a box where both remaining ramps can be positive,
  monotonicity and integer square roots bound $p$ on the active part.
  Intersect with $[-1,3/8-2^{-32}]$, which contains every possible
  projected product. The reconstructed weighted pair polynomial uses
  cells $p=(a+z)/128$ with $0\le z\le1$. Round each power coefficient
  upward and apply interval Horner evaluation. Multiply the resulting
  upper bound by the two nonnegative ramps. After subtracting affine
  slopes the remainder is bilinear between kinks, so checking the corners
  and kink lines suffices. Add the slopes back to the edge ordinates.
* In the 8D checks, coordinates use $2^{35}$ units with $d=11$ and
  $10d(d\,2^{35})^3<2^{124}$. The global check retains $2^{32}$ units.
  The square-root radicand fits unsigned 128 bits since both active
  heights are positive. Each Horner coefficient fits signed 64 bits.
  At most 23 terms of absolute value at most $2^{63}$ contribute to
  an ordinate before upward rounding. The intermediate magnitude is
  below $2^{69}$, the products with a coordinate below $2^{102}$ and
  the kink numerators below $2^{114}$. The finer hat interpolations
  have slope parameter at most 256 and the same price and population
  limits as in the earlier bisector and common-neighbor checks.

## Search and reproducibility

The search used the earlier degree-32 factors as a starting point at the
new cardinality. Weighted tight triples supplied trial distributions of
the projected pair products. For each slope we minimized the local pair
expression over positive semidefinite blocks, adding violated 8D triples
between grid nodes. We then optimized the global factors and prices with
these pair polynomials available. Boxes left unresolved by subdivision
supplied additional constraints near hinge intersections. Several grid
solutions failed the continuous tests. Only the two retained local
certificates and the final global witness are needed for replay.
