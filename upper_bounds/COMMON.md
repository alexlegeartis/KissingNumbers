# An independent certificate for $\tau(9)\le361$

The [certificate](bisectors_9.json.xz) excludes 362 unit vectors in
$\mathbb R^9$ with all distinct inner products at most $1/2$. Subsets
then exclude every larger cardinality. This matches the integer bound in
[Chance Kremer’s Wave 5](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds/wave5).
The two arguments have separate inputs. No symmetry, integrality of
inner products or extremal selection is assumed. The [newer certificate](NEIGHBORS.md)
excludes $N=361$ as well. This page preserves the first proof.

## A bound for the other points near both endpoints

Fix $x,y$ in the code and write $t=x\cdot y$. For $z\ne x,y$ write
$u=x\cdot z$, $v=y\cdot z$, $s=u+v$ and $w=u-v$. Use the three functions

$$
J_e(s)=\max(0,1+e(s-1)),\qquad e\in\{16,64,256\}.
$$

Since $u,v\le1/2$, we have $0\le J_e\le1$. Positive weight requires
$s>c=1-1/e$, hence $|w|\le1-s<1-c$. For $-30\le i\le22$ let

$$
\phi_i(t)=\max(0,1-|64t-i|),\qquad a=(i-1)/64,\quad b=(i+1)/64.
$$

We prove $\sum_{z\ne x,y}J_e(s)\le K_{e,i}$ for every $t\in[a,b]$.
On that interval the span of $x,y$ has dimension two. The coordinates
of $z$ along the normalized sum and difference are
$s/\sqrt{2(1+t)}$ and $w/\sqrt{2(1-t)}$. Write $r_z$ for the remaining
seven-dimensional projection. Set

$$
P=\frac{c^2}{2(1+b)},\quad \delta=\frac{(1-c)^2}{2(1-b)},\quad
M=\tfrac12-P+\delta,\quad L=1-\frac{1}{2(1+a)}-\delta .
$$

For positive-weight points, $L\le\|r_z\|^2\le1-P$. The inner product
of any two distinct such projections is at most $M$. The term
$+\delta$ allows opposite signs of their difference coordinates.

* If $M<0$, at most eight projections can occur. An affine dependence
  among nine would give equal positive combinations on disjoint
  nonempty supports. Their inner product would be negative. Also,
  for $k>0$ active points, $0\le\|\sum r_z\|^2\le k(1-P)+k(k-1)M$.
  Take $K_{e,i}=\min(8,\lfloor1-(1-P)/M\rfloor)$.
* Otherwise the [rational computation](common.py) checks $L>0$
  and $7M^2<L^2$. Normalize the projections. Their pair cutoff is
  $q=M/L<1/\sqrt7$, so distinct points give distinct unit vectors.
  Use $f(X)=(X-q)(X+p)^2$ with $p=(1+q)/(1+7q)$.
  In the normalized 7D Gegenbauer basis the four coefficients are
  $(2p-q)/7-qp^2$, $1/3+p^2-2pq$, $6(2p-q)/7$ and $2/3$.
  The first is positive and the others are nonnegative.
  Summing $f$ over ordered pairs gives $k^2 f_0\le k f(1)$ because
  off-diagonal values are nonpositive. Take $K_{e,i}=\lfloor f(1)/f_0\rfloor$.

These counts use only pair separation between the other points.
They cost 159 small rational calculations, with no fourth variable
in the subsequent sign test.

## Combining the inequalities

Start with $F+\bar C$ from the [bisector proof](BISECTORS.md), including
its 68 prices for finite caps. On each edge add to $C(t,u,v)$

$$
\sum_{e,i}\lambda_{e,i}\phi_i(t)\bigl[K_{e,i}-(N-2)J_e(u+v)\bigr].
$$

For every fixed edge, averaging over the other $N-2$ points gives a
nonnegative result. The same holds after averaging over all three
choices of edge. The exact test proves that the resulting expression
plus $2^{-30}$ is nonpositive on the entire Gram domain. This contradicts
the nonnegative mean. All 33 Gram blocks, the 64 pair coefficients and
the 227 prices are in the file. The last 159 entries encode
$2^{46}\lambda_{e,i}/3$ in increasing $e$, then increasing $i$.
The counts are recomputed independently of the stored data.

The [integer envelope](common9.hpp) replaces each $J_e$ by either
zero or its affine branch throughout a box. Either lower bound gives an
upper bound after multiplication by the negative coefficient. Subtract
arbitrary affine slopes in $t$ and $s$ and split at each knot. Each
remainder is bilinear, so its maximum is at a vertex. The code rounds
the vertex bounds upward and puts the slopes back on the three edges.
For $U=2^{32}$, $|1+e(s-1)|\le769$, $K\le52$, $N-2\le360$ and prices
at most $2^{40}$, the sum of three knot numerators scaled by $U$ is
below $2^{93}$ in magnitude. Interpolation multiplies by at most
$U/64=2^{26}$. The normalized slopes and width products fit the same
128-bit arithmetic as the original [bisector terms](BISECTORS.md).

## Reproduce the result

Run from the repository root with Python 3.10+ and a C++17 compiler
supporting `__int128`. The proof uses the standard library only.

```sh
python -B -S -m upper_bounds --initial --jobs 12 9
KISSING_FULL_DEGREE=1 python -B -S -m upper_bounds --initial --jobs 12 9
```

The first command uses [local degree reduction](FAST.md). The second
checks the original polynomials throughout. The respective traversal
counts for the released certificate are 121,317 and 108,089 boxes.
These counts include interior nodes. A smaller polynomial can be
cheaper to process even when it needs more subdivisions.

## Repeating the numerical search

The [optional optimizer](refine_9.py) uses NumPy and SciPy.
Its [starting data](warm_9.npz) hold Chebyshev factors of a
degree-32 numerical iterate, pair and price coefficients and 9,624
sample triples. We collected trial maxima, points near knots, contact
faces and centers of boxes that the original subdivision had left open,
keeping one sample per triple rounded to eight decimals. The starting
iterate fails even on these samples. No final matrix file is loaded by
the optimizer.

The four steps differentiate the first seven columns of the first
eleven block factors. Each step solves successive regularized minimax
problems, keeping the strongest dual constraints and adding sampled
violations. Updating factors preserves a positive semidefinite Gram
representation. The optimizer converts them to rational power
coefficients and runs the full exact checker before writing a fresh file.

```sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python -B -m upper_bounds.refine_9 --jobs 12 --output candidate.json.xz
```

With Python 3.12.16, NumPy 2.0.2 and SciPy 1.13.1 on the shared EPYC
7543 host, two runs took 23 and 40 seconds through conversion, or 39
and 54 seconds including compilation and exact replay with 12 threads.
Both produced the same file and verified 122,122 boxes.

This is a warm start. It omits discovery of the initial iterate and
sample set. Floating-point libraries can change the candidate. A
negative sampled maximum alone proves nothing. The distributed proof
was found with adaptive maximization and has its own stored digest.
Further numerical trials with finer knots did not certify 360.
