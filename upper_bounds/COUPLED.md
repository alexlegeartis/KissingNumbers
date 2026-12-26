# Keeping the diagonal inside the three-point bound

The [current table](EXTENDED.md) extends the following proof to other dimensions and improves the 48D bound.

In 48 dimensions the earlier [certificate](coupled_48.json.xz) excludes 834,580,001 unit vectors
with distinct-pair inner products at most $1/2$. Taking subsets proves
**$\tau(48)\le 834{,}580{,}000$** without any assumption on symmetry or the set of
inner products. This saves 630,000 points over the [first coupled bound of 835,210,000](https://github.com/alexlegeartis/KissingNumbers/blob/c87dc5a79c731e966d4587faedc03c36b8422fab/upper_bounds/COUPLED.md)
and 1,670,000 over the [cap bound](CAP_PAIRS.md).

Run the following command at the repository root.

```sh
python -B -S -m upper_bounds --legacy 48
```

The cap proof bounded a univariate polynomial and a polynomial in
three variables separately. We now average the three edge terms on each triangle and check
the sum at compatible inner products.
The edge terms can have degree 64 while the three-variable polynomial
has degree at most 32 in each variable.

## The inequality

Let $P_i^{[n]}$ be the degree-$i$ Gegenbauer polynomial for the unit
sphere in $\mathbb R^n$, normalized to 1 at 1. Set $n=48$, $d=32$ and $N=m+1$.
For a root $x$ and two other points $y,z$, let
$u=x\cdot y$, $v=x\cdot z$, $t=y\cdot z$ and $R^2=(1-u^2)(1-v^2)$.
Write

$$
Q_k=R^k P_k^{[n-1]}((t-uv)/R),\qquad
W(u,v,t)=\sum_{k=0}^d Z_k(u,v)Q_k .
$$

Here $Q_0=1$, and $Q_k$ for $k>0$ extends polynomially with value zero
at a pole. Each $Z_k$ has a positive semidefinite coefficient matrix
$Y_k$ in powers $0,\ldots,d-k$ of both variables. For fixed $x$, the
matrix of $Q_k$ over $y,z\ne x$ is positive semidefinite by the addition
theorem on the sphere perpendicular to $x$ and scaling each row and
column by the corresponding projected length to power $k$. The entrywise
product with $Z_k$ is positive semidefinite. Summing over $y,z\ne x$,
**including $y=z$**, gives a nonnegative sum of $W$.

Let $S$ be the average of $W$ over the three choices of root. Define

$$
D(a)=W(a,a,1)=\sum_k(1-a^2)^k Z_k(a,a),\qquad
B(a)=\sum_{i=1}^{2d} b_i P_i^{[n]}(a),\quad b_i\ge0.
$$

Write $\overline f=(f(u)+f(v)+f(t))/3$. On ordered triples of
**distinct** points the following function has nonnegative mean.

$$
F=\frac{m-1}{m}S + \overline B+
     \frac{\overline D+B(1)}{m}.
$$

Indeed, sum the rooted inequality over $x$ and divide by $Nm^2$.
The $Nm(m-1)$ distinct triples give the first term. The $Nm$
diagonal contributions give the mean of $\overline D/m$, since
every distinct ordered pair occurs equally often in each edge position.
The remaining terms are the sum of $B$ over all ordered pairs divided
by $Nm$, nonnegative by the addition theorem in dimension $n$.

The certificate proves $F+2^{-30}\le 0$ wherever
$-1\le u,v,t\le1/2$ and $1+2uvt-u^2-v^2-t^2\ge0$.
Every triple of distinct code points satisfies these constraints by
Gram positivity. Its strictly negative mean contradicts the preceding
inequality. No cap estimate enters this certificate.

## Exact verification

The file stores the upper triangles of $Y_k$ and the list $b_1,\ldots,b_{64}$
as integer numerators with denominator $2^{232}$. The [reader](coupled.py) checks all 33
matrices by fraction-free elimination and uses
$D(a)=3S(a,a,1)-2Z_0(a,1)$ to recover the diagonal. It converts the
three-variable term and one copy of the edge term separately to
Bernstein form on $[-1,1/2]$. It rounds the ordinates upward on a common
dyadic lattice.

The [subdivision checker](triple.cpp) needs only a degree-$d$ tensor.
Here is the degree reduction for each edge on a box. If the degree-$2d$
ordinates are $r_0,\ldots,r_{2d}$, take

$$
A=\max\big(0,\max_{0<i<2d}(2r_i-r_{i-1}-r_{i+1})\big).
$$

The sequence $r_i+A i^2/2$ is convex, so

$$
2r_{i+j}\le r_{2i}+r_{2j}+A(i-j)^2 .
$$

Average over independent $i,j\sim\mathrm{Bin}(d,s)$ for local coordinate
$s\in[0,1]$. Their sum has law $\mathrm{Bin}(2d,s)$ and
$\mathbb E(i-j)^2=2ds(1-s)$. Thus the degree-$d$ ordinates

$$
r_{2i}+\left\lceil A i(d-i)/(d-1)\right\rceil
$$

give an upper polynomial. The checker adds these bounds along each
axis. It can certify a box by nonpositive ordinates or by adding
a nonnegative multiple of the Gram determinant to make the ordinates
nonpositive. Otherwise it subdivides the original tensor and degree-64
edges by outward-rounded midpoint averages and computes fresh bounds.
Symmetry allows checking only $u\le v\le t$. Any unresolved box fails.

For this mode, input magnitudes are below $2^{114}$ and stay so under
subdivision. The largest product in the edge reduction is below
$4\cdot 2^{114}\cdot 256=2^{124}$. All adjusted ordinates fit signed
128-bit arithmetic. The determinant comparison uses exact 256-bit
products. This replay used 97,451 boxes, including 227 applications of
the determinant test.

## Finding the certificate

We used the previous 48D matrices to initialize a search in a Chebyshev
basis. We varied their factors and the harmonic coefficients together. In the
second search we also kept recent changes to the factors as search
directions and added local maxima from unresolved boxes back to the
constraints. The optimizer served only
to select coefficients. The replay starts from the integer file and
needs no numerical solver or previous bound.
