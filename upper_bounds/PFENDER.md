# Separating the bounds from the Delsarte LP with one Pfender function

For each $9\le n\le96$ except 24, let $U_n$ be the [current integer
upper bound](bounds_9_96.csv). Let $L_n$ denote the infimum below, using
[Pfender's Theorem 4.3](https://arxiv.org/pdf/math/0501493#page=10) at angle
$\pi/3$. Our [certificates](pfender.csv) give

$$
\tau(n)\le U_n < R_n\le\lfloor L_n\rfloor.
$$

For example $U_{10}=547$ and $R_{10}=594$. The rational measures prove a
limitation of this specific family of bounds. They need not be realizable
as pair distributions. Other LP extensions and three-point optima remain open.

Run `python -B -S -m upper_bounds` to check both sides, or
`python -B -S -m upper_bounds.pfender` for the comparison alone. The
[reader](pfender.py) compares every output integer to the current tables.
Each [node and weight](pfender_witnesses.json) is stored as an integer
divided by $2^{156}$. We reuse the measures of December 29 and recompute
all gaps against the current bounds.

## Definition and proof

Let $P_k$ be the normalized Gegenbauer polynomial in dimension $n$ with $P_k(1)=1$.
For $-1\le t\le 1/2$ set $h(t)=\max(0,2t^2-1)$ if $t<0$ and zero otherwise.
Pfender's function $\phi$ satisfies $\phi(1)=1$ and $\phi(t)=-h(t)$ on this interval.

For any code point $x$, take the $m$ other points $y_i$ with
$u_i=-x\cdot y_i>1/\sqrt2$. Set $S=\sum_i u_i^2$. The separation condition gives

$$
S^2\le\left\|\sum_i u_i y_i\right\|^2
\le \frac{S+(\sum_i u_i)^2}{2}\le \frac{(m+1)S}{2}.
$$

Thus $\sum_{y\ne x}h(x\cdot y)=2S-m\le1$, including the empty case.
In particular $\sum_{x,y}\phi(x\cdot y)\ge0$.

Minimize $F(1)$ over the functions

$$
F=1+\sum_{k\ge1}a_kP_k+\lambda\phi,\qquad
a_k,\lambda\ge0,\qquad F(t)\le0\quad(-1\le t\le1/2)
$$

with finitely many nonzero coefficients of arbitrary degree. The addition
theorem and the preceding inequality imply $N^2\le\sum_{x,y}F(x\cdot y)\le NF(1)$
for every $N$-point code. This defines the upper bound whose infimum is $L_n$.

For each dimension the file supplies $t_j\in[-1,1/2]$ and $w_j>0$ satisfying

$$
1+\sum_j w_j P_k(t_j)\ge0\ (k\ge1),\qquad
\sum_j w_j h(t_j)\le1,\qquad 1+\sum_j w_j\ge U_n+1 .
$$

Indeed, for every admissible $F$ these checks give

$$
F(1)\ge F(1)+\sum_j w_jF(t_j)
=1+\sum_j w_j+\sum_{k\ge1}a_k(1+\sum_j w_jP_k(t_j))
+\lambda(1-\sum_j w_j h(t_j))\ge 1+\sum_j w_j.
$$

Taking the infimum and flooring proves the comparison. The displayed lower
bound in the CSV is $R_n=\lfloor1+\sum_j w_j\rfloor$. This argument also applies
to a convergent expansion with $\sum a_k<\infty$ since $|P_k(t)|\le1$.

## All degrees

For $1\le k<128$ the verifier uses $P_0=1$, $P_1=t$ and
$(n+k-2)P_{k+1}=(n+2k-2)tP_k-kP_{k-1}$. It clears denominators by scaling
$P_k$ by $2^{156k}(n-2)_k$, where $(a)_k$ denotes the rising factorial.

For $k\ge128$ let $Z$ be one coordinate of a uniform unit vector in
$\mathbb R^{n-1}$. The [Gegenbauer integral, DLMF 18.10.4](https://dlmf.nist.gov/18.10.E4)
and the fact that the squared modulus is at most one give

$$
|P_k(t)|=\left|\mathbb E(t+i\sqrt{1-t^2}Z)^k\right|
\le \mathbb E\left[\big(Z^2+(1-Z^2)t^2\big)^{64}\right].
$$

Since $Z^2$ has the
beta distribution with parameters $1/2,(n-2)/2$, the coefficient of $t^{2j}$
in this polynomial is
$\binom{64}{j}(1/2)_{64-j}((n-2)/2)_j / ((n-1)/2)_{64}$.
The verifier checks that the weighted sum of these bounds is strictly
below one. This proves all remaining inequalities simultaneously.

## Finding the measures

The [two-point data](bands_49_96.json.xz) already satisfied the extra inequality
in 29 high dimensions. In the remaining 58 rows a discretized LP selected
nodes and active constraints. We solved the resulting systems to 75 decimal
digits, multiplied the weights by $1-10^{-9}$ and rounded down. Verification
uses only the resulting rational measures.
