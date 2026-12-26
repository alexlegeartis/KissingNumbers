# Upper bounds from both directions of a pair bisector

**26 December 2026.** A constraint on points near a pair bisector strengthens
the [coupled three-point inequality](COUPLED.md#the-inequality). These bounds
hold for arbitrary kissing configurations. The starting column gives the
[previous bounds](EXTENDED.md), including [Gu’s 865 and 1,347](https://doi.org/10.5281/zenodo.25225801)
in dimensions 11 and 12 and our earlier 7,311 in dimension 16.

| Dimension | Starting upper | Excluded size | Upper bound | Decrease | Certificate |
|---:|---:|---:|---:|---:|---|
| 11 | 865 | 865 | **864** | 1 | [Data](bisectors_11.json.xz) |
| 12 | 1,347 | 1,347 | **1,346** | 1 | [Data](bisectors_12.json.xz) |
| 13 | 2,062 | 2,053 | **2,052** | 10 | [Data](bisectors_13.json.xz) |
| 14 | 3,172 | 3,154 | **3,153** | 19 | [Data](bisectors_14.json.xz) |
| 15 | 4,851 | 4,816 | **4,815** | 36 | [Data](bisectors_15.json.xz) |
| 16 | 7,311 | 7,273 | **7,272** | 39 | [Data](bisectors_16.json.xz) |

Run this from the repository root with Python 3.10+ and a C++17 compiler
supporting `__int128`. No solver or external certificate is needed.

```sh
python -B -S -m upper_bounds 11 12 13 14 15 16
```

## A cap inequality on every ordered edge

Let $X$ consist of $N$ unit vectors with distinct-pair inner products at most
$1/2$. Fix distinct $x,y$ and put $t=x\cdot y$. For independent signs $\delta,\epsilon\in\{1,-1\}$, put
$L=1+\delta t=\|x+\delta y\|^2/2$, $s=\epsilon(x+\delta y)\cdot z$ and
$H(s,L)=\max(0,\max(0,s)^2-L)$. Then

$$
\sum_{z\in X\setminus\{x,y\}} H(s,L)\le L.
$$

For $L=0$ all terms vanish. Otherwise put
$w=\epsilon(x+\delta y)/\sqrt{2L}$. Only points with $h_i=w\cdot z_i>1/\sqrt2$
contribute. If there are $k>0$ such points, write $A=\sum_i h_i^2$.
Projection on $w$, the pair cutoff and Cauchy–Schwarz give

$$
 A^2\le\left\|\sum_i h_i z_i\right\|^2
 \le\frac{A+(\sum_i h_i)^2}{2}\le\frac{k+1}{2}A.
$$

Thus $\sum_i(2h_i^2-1)\le1$. Multiply by $L$. The empty sum also satisfies
the inequality. The proof uses the pair cutoff **between the other points**
and imposes no symmetry or condition on how many points the cap contains.

## From edges to the contradiction

Write $u=x\cdot z$, $v=y\cdot z$. For arbitrary nonnegative functions
$\lambda_{\delta,\epsilon}(t)$, with equal weights for the two
orientations of $x-y$, define

$$
 C(t,u,v)=\sum_{\delta,\epsilon=\pm1}\lambda_{\delta,\epsilon}(t)
 \left[1+\delta t-(N-2)H(\epsilon(u+\delta v),1+\delta t)\right].
$$

For fixed $x,y$ its mean over the $N-2$ other points is nonnegative.
Exchanging $x,y$ permutes the two equally weighted difference terms.
The average $\bar C$ over the three choices of edge therefore has
nonnegative mean over ordered distinct triples.

Use the notation of the [coupled proof](COUPLED.md#the-inequality), with
$m=N-1$, in the given dimension. The addition theorem makes the mean of

$$
 F=\frac{m-1}{m}S+\overline B+\frac{\overline D+B(1)}m
$$

nonnegative on the same population. In particular $D$ includes the
diagonal of the rooted kernel. The certificates verify

$$
 F+\bar C+2^{-30}\le0
 \quad\text{for } u,v,t\in[-1,1/2],\quad 1+2uvt-u^2-v^2-t^2\ge0.
$$

This contradicts the two mean inequalities. Taking subsets also rules out
every larger size. Only the combined expression needs to have a sign.

## Exact verification across the two kinds of breakpoints

The [index](bisectors.json) fixes the excluded size and SHA-256 digest
of the uncompressed JSON. The [reader](__main__.py) reconstructs the
matrices and harmonic coefficients with denominator $2^{232}$ as in
[the coupled proof](EXTENDED.md#verifying-the-coupled-certificates).
For `grid` equal to $g$, the 47 integers `prices` encode values of
$2^g\lambda_{\delta,\epsilon}/3$ at $t=i/16$. Read these groups in order.

* For $x+y$ use $i=-15,\ldots,-1$.
* For $-(x+y)$ use $i=-15,\ldots,8$.
* For both $x-y$ and $y-x$ use $i=1,\ldots,8$.

All other knots from $-16$ to $8$ are zero in each group. Interpolate
linearly between consecutive knots. In 13–16D the last group vanishes.
All entries are nonnegative.
Round the upper Bernstein coefficients of $F+2^{-30}$ upward again onto
the $2^{-g}$ grid. No rounding of the stored weights is needed.

On each box the [integer code](bisectors.hpp) chooses a nonnegative
$p$ and either $c=0$ or $c=N-2$ separately for each edge and sign.
The term in square brackets in $C$ is bounded above throughout the box by

$$
 R(t,s)=(1+c)(1+\delta t)+c(p^2-2ps).
$$

Indeed $H(s,L)$ dominates both zero and $2ps-p^2-L$ for every $p\ge0$.
This remains valid if the box crosses the activation threshold, irrespective
of which formula is tighter at its center.

To bound $q(t)R(t,s)$ with $q=2^g\lambda_{\delta,\epsilon}/3$, remove two affine
slopes in the normalized $t,s$ coordinates. Split the $t$ interval at
every knot. On each part $[a,b]$ the product has bidegree $(2,1)$.
At each endpoint of the $s$ interval the three Bernstein ordinates are
the two endpoint values and the middle ordinate

$$
 \frac{q(a)R(b,s)+q(b)R(a,s)}2.
$$

Subtract the affine function at $a,b$ and $(a+b)/2$, respectively.
The largest residual ordinate over all parts bounds the remainder.
Restore the slopes, distributing the $s$ slope over $u,v$ with their
correct signs and interval widths. Round all upper contributions up,
including for negative slopes. These affine upper bounds enter the three
degree-$d$ edge polynomials **before** any sign test. The subdivision
and Gram determinant test then apply to the sum. The tester exploits
permutation symmetry only for the full expression.

For arithmetic bounds put $U=2^{32}$. Coordinates are integers in
units of $1/U$, $|s|,p\le2$, $c\le8192$ and $0\le q\le 2^{40}$.
The numerator of $q$ with denominator $U$ is at most $2^{72}$.
The code rounds $UR$ upward first, with magnitude below $2^{50}$,
then multiplies by this nonnegative numerator and divides upward by $U^2$.
The product fits in signed 128 bits. The resulting ordinates have
magnitude below $2^{58}$. Slope differences and interval-width products
with $d\le52$ fit as well. The twelve corrections together contribute
less than $2^{68}$ in magnitude to each adjusted ordinate, within the
[existing arithmetic bounds](EXTENDED.md#verifying-the-coupled-certificates).

## Discovery and scope

For 11D we initialized the search from
[Raval’s degree-17 witness](https://github.com/ruturajr-raval/kissing-number-11-certified-upper-bound/blob/88cf5b707a6c93dc1999a3af453bb54932010427/certificates/kn11-degree17-witness-v2.bin)
(SHA-256 `bed94876a6275e7e680c682a0aeca8b8e65e6d55ba7b0b5f5833c5bd640e8229`).
We increased the degree to 36 and varied multiple columns of the factors
in the projected blocks. Each quadratic program supplied weights on
candidate maxima. We used the weighted quadratic remainder to damp steps
that overestimated the decrease and refined the resulting witness on
boxes where the integer sign test remained inconclusive.

For 12–16D the search started from the [December 17 comparison matrices](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds)
in dimensions 13–15, the [degree-23 three-point data for 12D](https://github.com/calistra-labs/calistra-math-proofs/blob/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds/certs/kissing_d12.cert.json)
and the earlier 16D certificate. We expanded projected
kernels in a Chebyshev basis on $[-1,1/2]$ and varied their factors, the
nonnegative pair coefficients and the prices in successive
quadratic programs. When changing the target $N$, keeping
$(N-2)\lambda_{\delta,\epsilon}$ fixed preserves the negative hinge coefficient.
The search added candidate maximizers from unresolved boxes, including
points near knots and the contact face. Grids alone missed violations.
The stored dyadic matrices and weights determine the proof independently
of these numerical choices. The integer bounds do not establish the
exact kissing numbers or exhaustive priority.
