# Unrestricted kissing bounds in dimensions 25–48

The [comparison table](../README.md#unrestricted-records) gives 24 strict decreases from the December 17
bounds. For example, $\tau(43)\le151{,}020{,}570$ and
$\tau(48)\le840{,}594{,}531$. The only constraints on the points are unit norm
and inner products at most $1/2$ for distinct points.

## Replay

Use Python 3.10+ and a C++17 compiler supporting `__int128` (GCC or Clang).
From the repository root, the following commands check two examples, the full
new table, the 24 comparison certificates and small positive and negative controls.

```sh
python -B -S -m upper_bounds 43 48
python -B -S -m upper_bounds
python -B -S -m upper_bounds --reference
python -B -S -m unittest upper_bounds.test_certificates
```

The [reader](__main__.py) uses the Python standard library and compiles
one temporary executable with `CXX` (default `c++`).
All proof inputs are [local](#sources).
Only the displayed margin is rounded to a decimal. A positive margin is the
difference between a lower bound on the left side of (3) and its right side.

## A fixed-cardinality inequality

Let $X$ be a kissing configuration of $N$ unit vectors in $\mathbb R^n$,
$n\ge4$. Write $P_i$ for the Gegenbauer polynomial with parameter $(n-2)/2$ normalized at 1. The addition
theorem gives

$$
z_i=\frac{1}{N}\sum_{x,y\in X} P_i(x\cdot y)\ge0,\qquad z_0=N.
$$

For an ordered triple $x,y,w$ put $u=x\cdot y$, $v=x\cdot w$, $t=y\cdot w$.
Use $Q_0=1$, $Q_1=t-uv$ and, for $k\ge1$,

$$
(n-3+k)Q_{k+1}=(n-3+2k)(t-uv)Q_k-k(1-u^2)(1-v^2)Q_{k-1}.
$$

With $R^2=(1-u^2)(1-v^2)$ this is $Q_k=R^k P_k^{[n-1]}((t-uv)/R)$,
where the superscript changes the ambient dimension. The argument is the
inner product after projection to $x^\perp$ and normalization. For fixed
$x$, $Q_k$ is a positive semidefinite kernel on $y,w$ by the addition
theorem and diagonal rescaling. The polynomial formula extends to poles by
continuity.

Use the column $C_k(u)$ of **unnormalized** Gegenbauer polynomials of
parameter $(n-2)/2+k$ in degrees $0,\ldots,d-k$. Symmetrize the following
expression over all six permutations of $u,v,t$ to obtain $S$.

$$
\sum_{k=0}^d Q_k C_k(u)^T G_k C_k(v)
 +\sum_{(k,l,r,c)} c\,Q_k(l+ru)(l+rv).
$$

Each $G_k$ is positive semidefinite. The extra terms have $k\ge1$, $c\ge0$.
For fixed $x$, every summand is a positive semidefinite kernel by the
Schur product theorem. Symmetrization preserves the total sum over triples.
Retain the $k=0$ term. Put $D=\operatorname{diag}(C_0(1))$ and $K=DG_0D$.
Averaging the quadratic form of the vectors
$(\sum_y P_i(x\cdot y))_{i=0}^d$ over $x$ gives, by convexity,

$$
\frac{1}{N}\sum_{x,y,w} S(u,v,t)\ \ge\ z_{0:d}^T K z_{0:d}.
$$

Choose **signed** polynomials $A=\sum_{i=1}^{2d}a_i P_i$ and
$H=\sum_{i=1}^{d}h_i P_i$. For cap thresholds $s_j>1/2$ and prices
$\lambda_j\ge0$ require, throughout $I=[-1,1/2]$,

$$
3S(t,t,1)+A(t)\le U+\sum_j\lambda_j\mathbf{1}_{t\le-s_j}.\tag{1}
$$

For all $(u,v,t)\in I^3$ with $\Delta=1+2uvt-u^2-v^2-t^2\ge0$, require

$$
S(u,v,t)+\frac{1}{3}(H(u)+H(v)+H(t))+\beta\le0.\tag{2}
$$

Write $L=\sum_j\lambda_j M_n(s_j)$, where $M_n$ bounds the number in
each cap about $-x$. Put $m=N-1$, $b_i=a_i+(N-2)h_i$, extending $h$ by
zeros. Separate all-equal, two-equal and all-distinct triples. After
division by $N$ their counts are $1,3m,m(m-1)$. The distinct ordered
pair sum of $P_i$ divided by $N$ is $z_i-1$. In (2) each ordered pair
has exactly $N-2$ possible third points. Consequently

$$
z_{0:d}^T K z_{0:d} + \sum_{i=1}^{2d} b_i z_i
\ \le\ S(1,1,1)+mU+L+\sum_{i=1}^{2d} b_i-m(m-1)\beta.\tag{3}
$$

This lets the two inequalities share a single harmonic constraint. Require
$b_i\ge0$ above $d$. Set $y_0=N$ and $y_i=0$ off the listed free indices
for $1\le i\le d$. Solve $2(Ky)_i+b_i=0$ on those indices and check
$2(Ky)_i+b_i\ge0$ on the others. The supporting plane at $y$ bounds the
left side below by $y^TKy+\sum_{i=1}^d b_i y_i$, since $z_i\ge0$ and
$z_0=y_0$. Every new row strictly exceeds the right side. This excludes
$N$ points and any larger code by taking subsets.

## Cap counts used in 45, 47 and 48 dimensions

At height at least $s>1/2$ above $-x$, a pole excludes all other cap
points. Otherwise normalize the projections. Their products are at most
$q=(1/2-s^2)/(1-s^2)$ since $(1/2-ab)/\sqrt{(1-a^2)(1-b^2)}$
decreases in each height $a,b\ge s$ (the first derivative has sign
$a/2-b$). For $q<0$, nonnegativity of the squared norm of the sum gives
$M_n(s)=\lfloor1-1/q\rfloor$.

For $q\ge0$ let $p=n-1$, $pq^2<1$, $a=(1+q)/(1+pq)$.
The cubic $f(t)=(t-q)(t+a)^2$ has normalized coefficients in dimension $p$

$$
\left((2a-q)/p-qa^2,\quad 3/(p+2)+a^2-2aq,\quad
(2a-q)(p-1)/p,\quad(p-1)/(p+2)\right).
$$

The checker verifies nonnegativity and $f_0>0$. Summing $f$ over the
projected code gives $M_n(s)=\lfloor f(1)/f_0\rfloor$ since off-diagonal
terms are nonpositive. All cap bounds apply simultaneously at every root.

## Certificate format and continuous verification

* [Reference](reference.json) pins each seed. Its matrices
  are sums of pairs of exact binary64 values. The reference mode uses its
  original $A$, the two `tilt` entries at degrees 1 and 3 in units of
  $2^{-60}$ and $\beta=b_{11}+2^{-60}\,\mathrm{floor}$.
* [New rows](certificates.json) give the excluded `N`,
  coefficients `a` in units of $2^{-48}$, `H` starting at degree 1,
  total `beta`, `free`, `extras` as $(k,l,r,c)$ and `caps` as
  $(s,\lambda)$. The matrices alone are reused from the seeds.
* [Reconstruction](kernel.py) checks
  positive pivots by fraction-free elimination and expands the recurrence
  exactly. [Pair verification](bounds.py)
  splits at every jump, allowing the smaller deduction at a shared endpoint.
  Bernstein ordinates bound a polynomial by convexity. Subdivision averages
  round upward, so the maximum over all accepted pieces is a valid $U$.
* [Triple verification](triple.cpp)
  starts with upper dyadic Bernstein ordinates for (2). It checks symmetry
  before restricting to $u\le v\le t$. On each box it checks if some
  $\rho\ge0$ makes every ordinate of the left side plus $\rho\Delta$
  nonpositive. Positive ordinates force lower bounds on $\rho$. The least
  candidate is checked by exact cross products against all upper bounds.
  Otherwise subdivide, rounding upward. Any unresolved box fails the run.

## Discovery

Starting from [Kremer’s December matrices and retained slack](#sources),
we varied the pair coefficients, the full signed correction through up to
degree 17, nonnegative cap prices and sparse rank-one projected kernels.
The infimum of the left side of (3) over nonnegative moments is concave
in $b$. Trial moment vectors give linear
cuts for its hypograph. We alternated these cuts with violating pair and
triple locations, then rounded the coefficients. The replay checks the
entire continuous domain independently of the search.

## Sources

The [upper bounds table](../README.md#unrestricted-records) compares the new
certificates with [Chance Kremer’s 17 December 2026 bounds](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds).
The [earlier derivation](https://github.com/calistra-labs/calistra-math-proofs/blob/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds/december-17/derivation.md)
builds on [Qiyuan Gu’s retained contributions](https://doi.org/10.5281/zenodo.25225801).
The [25 December snapshot](../common/cohn_20261225.json) agrees on all
24 prior upper bounds. The lower bounds are used only to calculate the
fraction of the gap closed.

The compressed [input archive](calistra_25_48.json.xz) contains the original
24 three-point certificate texts from Calistra Labs, distributed under
[their MIT license](calistra-MIT-LICENSE.txt).
[Reference rows](reference.json) pin the SHA-256 digest and path of each
JSON file in the linked revision. The comparison bound, floor and tilts
come from [parameters.tsv](https://github.com/calistra-labs/calistra-math-proofs/blob/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds/december-17/parameters.tsv).
We recomputed the free indices. The verifier checks the digest after
decompression, reconstructs the polynomials and tests the inequalities
without using a reported objective.

To reconstruct the archive, check out revision
`ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce` of
[calistra-math-proofs](https://github.com/calistra-labs/calistra-math-proofs).
Run the following Python code from the `upper_bounds` directory and enter
the path of that checkout when prompted.

```python
import hashlib, json, lzma
from pathlib import Path

checkout = Path(input("Path to calistra-math-proofs > "))
refs = json.loads(Path("reference.json").read_text())
raw = {}
for n, row in refs.items():
    data = (checkout / row["path"]).read_bytes()
    assert hashlib.sha256(data).hexdigest() == row["sha256"]
    raw[n] = data.decode("utf-8")
payload = json.dumps(raw, separators=(",", ":")).encode()
Path("calistra_25_48.json.xz").write_bytes(lzma.compress(payload))
```
