# Conditional cap counts and projected neighbors in 49–96D

For every row of the [upper-bound table](EXTENDED.md#dimensions-4996) we prove a
bound for all finite sets $X$ of unit vectors in $\mathbb R^n$ satisfying
$x\cdot y\le 1/2$ for distinct $x,y$. The [data](bands_49_96.json.xz)
also certify the integer floor of the best pure Delsarte polynomial
bound, allowing arbitrary degrees. These two claims are independent.
The [December 27 witnesses](PROJECTED.md) use the refinements below.
The [December 29 proof](LAYERS.md) also groups common neighbors by
mean height. The original reader uses just the norm bound
for negative products, a single projection, zero squared-height price
and its original residual rule.

Write $N=|X|>0$ and use Gegenbauer polynomials $P_i^{[n]}$ normalized at 1.
For $f=\sum_i c_iP_i^{[n]}$ with $c_0=1$ and $c_i\ge 0$, the addition
theorem gives $\sum_{x,y} f(x\cdot y)\ge N^2$. Below, edge and triple
sums are ordered and have distinct vertices.

## Projecting a cap

If two points have heights $u,v$ above a unit pole, their normalized
projections to the perpendicular space have product at most

$$
\frac{1/2-uv}{\sqrt{(1-u^2)(1-v^2)}}.
$$

The partial derivative in $u$ has the sign of $u/2-v$. For a lower
height $h>1/2$ the expression decreases in both variables, and a point
at the pole precludes all other points in the cap. Thus we can use
$q=(1/2-h^2)/(1-h^2)$ as an upper product in dimension $n-1$.
For $9/20\le h\le1/2$ the same argument works if the heights are
at most $7/8$. From an unrestricted cap remove at most one point of
height $>7/8$ first, since $2(7/8)^2-1>1/2$. This extra point is
only needed for the negative residual intervals below.

Let $C(h)$ denote the projected bound before such an extra point.
For $q<0$ the squared norm of the sum gives $\lfloor 1-1/q\rfloor$.
Otherwise the [cap reader](cap_polynomials.py) constructs a polynomial
$(s-q)Z(s)^2$, optionally multiplied by $1+s$. Its sign on $[-1,q]$
follows by construction. The reader accepts it only after checking exact
nonnegative normalized coefficients in dimension $n-1$ and a positive
constant coefficient. The floor of the value at 1 divided by the constant
coefficient bounds the count by the addition theorem. Only $h^2$ is needed.

For $q<0$ the refined count also takes the minimum with $n$. More
than $n$ points in $\mathbb R^{n-1}$ would admit a nonzero affine
dependence. Moving the negative coefficients to the other side gives
two equal positive combinations with disjoint nonempty supports. Their
inner product is strictly negative, impossible for a squared norm.
At $q=0$ the rank argument is inapplicable.

## Sharing the cost of nearly opposite pairs

For $1/2<h\le A<1$ require $Ah>1/2$ and $A^2+h^2-Ah>3/4$.
A point of height at least $A$ above $-x$ excludes every other point
of height at least $h$. Indeed their inner product would be at least
$Ah-\sqrt{(1-A^2)(1-h^2)}>1/2$. Hence for $t=x\cdot y$ the function

$$
g_{h,A}(t)=\mathbf1_{t\le-h}+(C(h)-1)\mathbf1_{t\le-A}
$$

has sum at most $C(h)$ over $y\ne x$. Let $g=\sum\lambda_{h,A}g_{h,A}$
for nonnegative prices and $G=\sum\lambda_{h,A} C(h)$.
All these bounds apply at the same time at each root.

### A single budget for squared heights

Let $u_i=(-x)\cdot y_i$ run over the $m$ heights greater than $1/\sqrt2$
at a fixed root $x$. Put $S=\sum u_i^2$ and $v=\sum u_i y_i$. Then

$$
S^2=((-x)\cdot v)^2\le\|v\|^2
\le \tfrac12\big(S+(\sum u_i)^2\big)\le\tfrac12(m+1)S.
$$

For $S>0$ this gives $2S-m\le1$. The empty sum also satisfies the bound.
Consequently $w(t)=\max(0,2t^2-1)$ for $t<0$ and zero otherwise costs at
most one per root. For a price $\mu\ge0$ add $\mu w$ to $g$ and $\mu$ to $G$.

## Neighbors near contact

An optional interval $[a,1/2]$, with $9/20<a<1/2$, defines the
neighbors of each $x$. Write $k_x$ for their number and $I$ for the
interval indicator. Let $Q$ have nonnegative normalized coefficients
in dimension $n-1$ with $Q_0>0$. For distinct neighbors $y,z$ let
$s$ be the inner product after projection perpendicular to $x$ and
normalization. For any supplied positive integer $M$,

$$
Q_0(2M k_x-M^2)\le Q_0 k_x^2
\le Q(1)k_x+\sum_{y,z\text{ neighbors of }x,\ y\ne z} Q(s).
$$

Fix the edge $y,z$ of product $t$. A common neighbor $x$ has height at
least $a\sqrt{2/(1+t)}$ above the direction of $y+z$. Thus $t\ge 2a^2-1$
and on a piece ending at $r$ the number of such $x$ is at most
$C(a\sqrt{2/(1+r)})$. These heights exceed $1/2$. For the projected
product the same derivative calculation, now with sign $tu-v<0$, gives

$$
\max(-1,(t-1/4)/(3/4))\le s\le (t-a^2)/(1-a^2).
$$

### A second projection for common neighbors

Write $H^2=2a^2/(1+r)$ and first use the count $C(H)$ above. When
$H^2<1/2$, the product bound $q=(1/2-H^2)/(1-H^2)$ is positive.
A second bound uses the width of the neighborhood interval.

For $t<-1/4$ every height $p$ along $y+z$ satisfies
$p^2>2(9/20)^2/(3/4)=27/50$. Projection gives a product at most
$-2/23$, hence at most $\lfloor1+23/2\rfloor=12$ points.
This also covers a singleton at the pole.

For $t\ge-1/4$, let $u=x\cdot y$ and $v=x\cdot z$. Then
$p^2=(u+v)^2/(2(1+t))\le2/3$. After projection perpendicular
to $y+z$ and normalization, the squared coordinate in the unit direction
of $y-z$ is bounded by

$$
\frac{(u-v)^2}{2(1-t)(1-p^2)}\le 3(1/2-a)^2=\delta<1.
$$

Project again perpendicular to $y-z$ and normalize. The numerator of
each new product is at most $q+\delta$, and the denominator is at
least $1-\delta$. Thus $q'=(q+\delta)/(1-\delta)$ bounds products in
dimension $n-2$. When $q'\le3/10$, use the same polynomial test with
ambient parameter $n-1$ and squared height $(1/2-q')/(1-q')$ to get
a count $C'$. The height is just a way to supply the desired angle.
Use $\min(C(H),\max(12,C'))$ on the whole piece, including pieces
crossing $-1/4$. Otherwise retain the first count.

Define $E(t)$ on this piece as the count bound times the maximum of
zero and the values of $Q$ on that interval. Take $E=0$ below $2a^2-1$.
With $B=2M Q_0-Q(1)$, summation over roots and exchange of the sums give

$$
B\sum_{\rm edges} I(t)\le N Q_0 M^2+\sum_{\rm edges} E(t).
$$

In rows without this interval all its terms are zero.

## Continuous comparison and integer rounding

The [reader](bands.py) bounds $f(t)+E(t)-B I(t)-g(t)$ above on each
piece of $[-1,1/2]$. It splits at every jump. At a shared endpoint use
the piece with the indicated closed threshold. Either adjacent common
neighbor count bound covering an endpoint suffices. For clarity, $g$
can only increase at a negative threshold relative to its right limit.

For the squared-height term on a negative piece, the corrections $0$
and $\mu(1-2t^2)$ both bound $-\mu w(t)$ above. Take the smaller of the
two upper bounds on the corrected polynomial. The extra split near
$-1/\sqrt2$ only improves precision. This correction vanishes wherever
$E$ may be nonzero.

To bound $E$, include zero, the moving endpoints of the projection
interval and the endpoint $-1$ when clipped. For an affine endpoint
$s(t)$, bound $f(t)+C Q(s(t))$ as a single polynomial. Any positive
interior maximum of $Q$ must be stationary. Exact Bernstein subdivision
on $[-1,1/2]$ discards intervals with nonpositive ordinates or strictly
monotone ordinates. A constant polynomial needs only endpoints. At
depth 52 retain the maximum ordinate on each remaining interval $[l,r]$.
Such an interval is relevant only between $a^2+(1-a^2)l$ and
$1/4+(3/4)r$. Split there too. At equality the moving endpoint already
covers the stationary value. The separate maximum routine rounds
Bernstein ordinates and all midpoint averages upward on a $2^{-112}$
grid. Stopping early keeps an upper bound.

Let $U_j$ denote the resulting upper bounds. For pieces wholly in
$[9/20,1/2]$ or $[-1,-9/20]$, use $C_j=C(\min |t|)$ with the extra
point described above when needed. The refined reader also splits
at $\pm1/8$ and $\pm1/4$. On any remaining piece of one sign with
$h=\min |t|\ge1/8$ and $\max |t|\le2h$, all heights relative to
the appropriate pole lie in $[h,2h]$. The same derivative is nonpositive
since $u/2\le h\le v$. Hence $C(h)$ applies to that piece alone.
Choose $\epsilon$ at least the maximum of zero and the $U_j$ for the
pieces without counts. Put
$T=\sum_{j\text{ with cap}} C_j\max(0,U_j-\epsilon)$. Each root
pays at most $(N-1)\epsilon+T$. Any overlap of endpoint charges is safe.
Combining the three inequalities and checking $\epsilon<1$ gives

$$
N\le \frac{f(1)+G+Q_0 M^2+T-\epsilon}{1-\epsilon}.
$$

The earlier rule uses the least allowed $\epsilon$. The refinement
also tries every larger capped $U_j<1$ as $\epsilon$ and takes the
smallest resulting bound. Each choice separately proves the claim.
The reader takes the floor using rational arithmetic. The coefficients
of $f,Q$ and the prices are integers divided by $2^{108}$.

## Sharp integer comparison for the two-point LP

For each $n$ let $L$ be the stored `lp`. The [comparison reader](two_point.py)
checks a polynomial $p$ with nonnegative normalized coefficients, $p_0>0$,
$p\le0$ on $[-1,1/2]$ and $\lfloor p(1)/p_0\rfloor=L$. This supplies one
side. For the other, the file gives nodes $t_j$ in that interval and
positive weights $w_j$ with $1+\sum_j w_j\ge L$. The denominator for
`dual`, `nodes` and `weights` is $2^{156}$. We check

$$
1+\sum_j w_jP_k^{[n]}(t_j)\ge0\qquad (k\ge1).
$$

Degrees 1 through 127 use exact recurrence. For all $k\ge128$ use the
[normalized Gegenbauer integral](https://dlmf.nist.gov/18.10.E4).
If $Z$ is a coordinate of a uniform unit vector in $\mathbb R^{n-1}$, then

$$
|P_k^{[n]}(t)|=\left|\mathbb E(t+i\sqrt{1-t^2}Z)^k\right|
\le\mathbb E(t^2+(1-t^2)Z^2)^{64}.
$$

The base is in $[0,1]$. Compute the right side by the binomial theorem
with $\mathbb E Z^{2j}=\prod_{i=1}^{j}(2i-1)/(n+2i-3)$, from the
coordinate density proportional to $(1-z^2)^{(n-4)/2}$. Its weighted
sum over all nodes is strictly below 1. Thus every admissible two-point
polynomial $p$ satisfies

$$
p(1)\ge p(1)+\sum_j w_jp(t_j)\ge L p_0.
$$

This proves the floor of the infimum over all degrees. It provides
no lower bound for actual codes and does not limit stronger methods.

## How we found the data

We solved scaled, discretized linear programs for the pair polynomials.
We refined active nodes, masses and coefficients at high precision using
the equality and stationarity equations. We then searched over cap pairs
and neighborhood intervals, adding constraints where the polynomial
comparison failed. Only the integer archives and the checks above enter
the proof. No numerical optimizer, sampled sign test or external table
is required for replay.
