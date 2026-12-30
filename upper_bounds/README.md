# Unrestricted kissing bounds in 9–96D except 24D

The [current table](EXTENDED.md) gives 87 verified integer upper bounds
for unit vectors with distinct inner products at most $1/2$. No symmetry
assumption is needed. The sharp 24D polynomial is a separate control.

[Bounds CSV](bounds_9_96.csv) · [Proof and controlled comparisons](SYNTHESIS.md) · [LP comparison CSV](pfender.csv) · [History](../records/UPPER.md#by-dimension)

## Changes on 30 December 2026

The [December 30 analysis](SYNTHESIS.md) lowers **43** of the December 29
bounds at fixed polynomial coefficients. In 48D the bound falls from
834,570,813 to **834,569,616**. In 89D it falls from 601,597,427,012,275
to **601,597,407,418,662**.

| Dimensions | Proof | Decreases since December 29 |
|---|---|---:|
| 9 | [Projected neighborhoods](NEIGHBORS.md) | 0 |
| 10–23 | [Adaptive bisector inequalities](ADAPTIVE.md) | 0 |
| 25–48 | [Reusing the matrices at smaller cardinalities](SYNTHESIS.md#fixed-matrices) | 6 |
| 49–96 | [Nested cap counts and two-coordinate projections](SYNTHESIS.md#nested-cap-counts) | 37 |

In every row the integer bound is strictly below the floor of the best
[Delsarte LP with one Pfender function](PFENDER.md) over all degrees.
The rational measures bound what this LP can prove. They do not give
lower bounds on the sizes of actual codes.

## Replay

From the repository root, use Python 3.10+ and a C++17 compiler supporting
`__int128` (GCC or Clang). Choose a worker count suitable for the machine.
The first command verifies all 87 bounds and all 87 LP comparisons.
The second checks a sample across the different methods.

```sh
python -B -S -m upper_bounds --jobs 8
python -B -S -m upper_bounds --jobs 4 9 18 48 72 89
```

### Additional checks

| Command | What it checks |
|---|---|
| `python -B -S -m upper_bounds --compact --jobs 8` | The same bounds with shorter global coefficients |
| `python -B -S -m upper_bounds.ablation` | [154 removals and 39 smaller targets](obstructions.csv) on both coefficient grids |
| `python -B -S -m upper_bounds.study --jobs 8` | [18 controlled calculations per dimension](ranked.csv) in 49–96D |
| `python -B -S -m upper_bounds.pfender` | The [all-degree comparison](PFENDER.md) using the supplied table |
| `python -B -S -m upper_bounds 24` | The sharp 24D upper bound of 196,560 |
| `python -B -S -m unittest upper_bounds.test_synthesis` | Small exact checks of the new arguments |

The [reader](__main__.py) uses the Python standard library and compiles
one temporary executable with `CXX` (default `c++`).
All proof inputs are [local](#sources).
For 49–96D the checker uses Python alone and certifies the two-point LP floor too.

The [fast replay guide](FAST.md) explains the CPU budget, the optional
24D control, and how to repeat the checks at full degree. The
[earlier 9D search](COMMON.md#repeating-the-numerical-search) targets 361.
Use `--initial 9` for that certificate and `9` for the new bound of 360.
Use `--compact` to check the shorter coefficients, or `--before-ranks` for the December 29 bounds.
Use `--before-layers` to replay the [December 27 bounds](PROJECTED.md) in 49–96D.
Use `--before-projection` to replay the December 26 bounds in that range.
Use `--before-refinement` for the earlier 25–96D bounds.
Use `--before-transfer` for the earlier 10–23D and 25–96D bounds.

## Earlier certificates

The proofs and comparison below describe the **earlier 30 bounds** (`--legacy`).
Use `--initial` for the first certificate of that release.
Use `--previous 48` to replay the intermediate bound of 836,250,000.

| Dimension | 25 December | 26 December | Further decrease | Further gain |
| ---: | ---: | ---: | ---: | ---: |
| 40 | 53,038,080 | **53,027,000** | 11,080 | 0.020891% |
| 41 | 75,169,000 | **75,154,500** | 14,500 | 0.019290% |
| 42 | 106,390,751 | **106,250,000** | 140,751 | 0.132296% |
| 43 | 151,020,570 | **150,960,000** | 60,570 | 0.040107% |
| 44 | 213,074,125 | **212,930,000** | 144,125 | 0.067641% |
| 45 | 305,324,303 | **305,205,000** | 119,303 | 0.039074% |
| 46 | 429,932,406 | **429,330,000** | 602,406 | 0.140116% |
| 47 | 599,075,082 | **598,700,000** | 375,082 | 0.062610% |
| 48 | 840,594,531 | **834,580,000** | 6,014,531 | 0.715509% |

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
$z_0=y_0$. For the rows using the reference matrices, this lower bound strictly exceeds the right side. This excludes
$N$ points and any larger code by taking subsets.

## Full blocks

* The [16D certificate](blocks_16.json.xz) excludes $N=7{,}312$ with $d=28$.
* The [19D certificate](blocks_19.json.xz) excludes $N=24{,}366$ with $d=32$.
* The [20D certificate](blocks_20.json.xz) excludes $N=36{,}128$ with $d=32$.
* The [21D certificate](blocks_21.json.xz) excludes $N=53{,}422$ with $d=32$.
* The [22D certificate](blocks_22.json.xz) excludes $N=80{,}634$ with $d=32$.
* The [23D certificate](blocks_23.json.xz) excludes $N=122{,}084$ with $d=28$.
* The [40D certificate](blocks_40.json.xz) excludes $N=53{,}027{,}001$ with $d=30$.
* The [41D certificate](blocks_41.json.xz) excludes $N=75{,}154{,}501$ with $d=31$.
* The [42D certificate](blocks_42.json.xz) excludes $N=106{,}250{,}001$ with $d=30$.
* The [43D certificate](blocks_43.json.xz) excludes $N=150{,}960{,}001$ with $d=31$.
* The [44D certificate](blocks_44.json.xz) excludes $N=212{,}930{,}001$ with $d=30$.
* The [45D certificate](blocks_45.json.xz) excludes $N=305{,}205{,}001$ with $d=30$.
* The [46D certificate](blocks_46.json.xz) excludes $N=429{,}330{,}001$ with $d=30$.
* The [47D certificate](blocks_47.json.xz) excludes $N=598{,}700{,}001$ with $d=31$.
* The [48D certificate](coupled_48.json.xz) excludes $N=834{,}580{,}001$ by [coupling the edges](COUPLED.md).

For the remaining rows and the previous 48D bound, replace $C_k(u)$ by the monomial
column $(1,u,\ldots,u^{d-k})^T$ and use the supplied symmetric matrices
$Y_k$ in place of $G_k$. Their positive pivots give the same kernel
positivity. In particular $\sum_{x,y,w} S(u,v,t)\ge0$.

Write $B=\sum_{i=1}^{2d} b_iP_i$ with $b_i\ge0$. Use the supplied
polynomial $H$ in ascending powers **including its constant term** and
set $A=B-(N-2)H$. For 43D, (1) includes a cap price.
For the previous 48D bound the right side of (2) is a sum of nonnegative allowances on
specified sets of triples. The [cap argument](CAP_PAIRS.md) bounds their
total divided by $N$ by $W$. In the other dimensions $W=0$.
Every distinct ordered pair occurs $N-2$ times, so $H$ cancels exactly.

$$
0\le \frac1N\sum_{x,y,w} S(u,v,t)+\sum_i b_i z_i
\le S(1,1,1)+mU+L+W+\sum_i b_i-m(m-1)\beta.
$$

The right side is always negative, about $-10^{-4}$ below dimension 24, $-1$ in 43D
and $-5$ for the other full blocks.
Taking a subset of size $N$ excludes larger codes too. This argument
uses neither the old matrices nor a lower bound construction.

## Cap counts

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

In 43D the only threshold is $13/16$, with price 400. The projected
inner product is at most $-41/87$, so a cap contains at most three
points and $L=1200$. This term allows extra slack for nearly opposite
pairs. To localize the correction we subtracted the following term
from $H$ before dyadic rounding, with $T_{31}$ the Chebyshev polynomial.

$$
\frac{400}{N-2}\,
\frac{T_{31}((32t+5)/21)}{T_{31}(-9/7)}.
$$

The ratio equals one at $-1$. Its numerator is bounded in absolute value
by one on $[-13/16,1/2]$. The verifier uses the rounded polynomial
and checks both intervals directly.

## Certificate format and continuous verification

* [Reference](reference.json) pins each seed. Its matrices
  are sums of pairs of exact binary64 values. The reference mode uses its
  original $A$, the two `tilt` entries at degrees 1 and 3 in units of
  $2^{-60}$ and $\beta=b_{11}+2^{-60}\,\mathrm{floor}$.
* Each **full blocks** file stores the upper triangle of each $Y_k$ in
  row order, starting at its diagonal. Block sizes decrease from $d+1$
  to 1. Divide the matrix entries, `H`, `b` and `beta` by $2^{90}$.
  Optional `caps` give exact rational thresholds and prices.
  The previous 48D `wedges` field stores [triple allowances](CAP_PAIRS.md).
  The index gives the SHA-256 of the decompressed JSON. The optional
  `initial` field holds the complete superseded certificate.
* [Rows using the reference matrices](certificates.json) give the excluded `N`,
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
  For the previous 48D bound a box also passes if its maximum is covered by the allowances
  guaranteed throughout it. Otherwise subdivide, rounding upward.
  Any unresolved box fails the run.

## Discovery

We factored Kremer’s initial kernels in the Chebyshev basis on $[-1,1/2]$,
padding with zeros to the degrees above. We varied blocks 0–8 in 16D,
0–9 in 19–23D and 44D, 0–13 in 48D, and 0–10 in the other full blocks. We used
successive quadratic programs to fit them together with the pair and
triple corrections. We added points from unresolved Bernstein boxes,
then fixed the matrices and adjusted the polynomials by linear programming.
The final dyadic matrices and inequalities are checked from scratch.

For the first 25–48D certificates, starting from [Kremer’s December matrices and retained slack](#sources),
we varied the pair coefficients, the full signed correction through up to
degree 17, nonnegative cap prices and sparse rank-one projected kernels.
The infimum of the left side of (3) over nonnegative moments is concave
in $b$. Trial moment vectors give linear
cuts for its hypograph. We alternated these cuts with violating pair and
triple locations, then rounded the coefficients. The replay checks the
entire continuous domain independently of the search.

## Sources

The [December release table](../RELEASE_COMPARISONS.md#unrestricted-records)
compares the earlier certificates with [Chance Kremer’s 17 December 2026 bounds](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds).
The [earlier derivation](https://github.com/calistra-labs/calistra-math-proofs/blob/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds/december-17/derivation.md)
builds on [Qiyuan Gu’s retained contributions](https://doi.org/10.5281/zenodo.25225801).
The [25 December snapshot](../common/cohn_20261225.json) agrees on all
32 prior upper bounds. [Qiyuan Gu](https://doi.org/10.5281/zenodo.25225801)
also obtained 16,368 in 18D, 24,366 in 19D and 122,084 in 23D. The lower bounds are used only to calculate the
fraction of the gap closed. The [earlier 26 December snapshot](cohn_20261226.json)
records our first 26 bounds. The [21:21 UTC snapshot](cohn_20261226_2121.json)
credits us for 32 earlier upper bounds in 16–23D and 25–48D.
The [refined certificates](REFINED.md) improve all 24 entries in 25–48D. The [adaptive certificates](ADAPTIVE.md)
improve all fourteen entries in 10–23D. Cohn’s [MIT archive](https://dspace.mit.edu/handle/1721.1/153312)
covers dimensions 1–48.

The compressed [input archive](calistra.json.xz) contains the original
30 three-point certificate texts from Calistra Labs, distributed under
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
Path("calistra.json.xz").write_bytes(lzma.compress(payload))
```
