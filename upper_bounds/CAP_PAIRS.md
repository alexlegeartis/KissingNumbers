# Counting exceptional triples with spherical caps

The [previous 48D certificate](blocks_48.json.xz) excludes $N=836{,}250{,}001$ points, so
$\tau(48)\le 836{,}250{,}000$. It applies to every code of unit vectors
with distinct-pair inner products at most $1/2$. Replay it from the
repository root with

```sh
python -B -S -m upper_bounds --previous 48
```

The [current 48D proof](COUPLED.md) improves this bound without cap estimates.

## From single caps to triples

Write $u\le v\le t$ for the three inner products in an unordered
triangle. Fix a vertex $x$. Among the other code points, let $M(a)$
bound the number with $x\cdot y\ge a$, or with $x\cdot y\le-a$ when
$a\ge7/16$. The same bound works at every vertex.

The [three-point inequality](README.md#full-blocks) normally asks
$S+(H(u)+H(v)+H(t))/3+\beta\le0$. We allow a positive right side
on a short list of regions. The following table bounds the number of
**ordered** triples in each region, divided by $N$.

| Region | Bound |
| --- | ---: |
| $u\le-h$ | $3(N-2)M(h)$ |
| $u\le-h$ and $t\ge s$ | $6M(h)M(s)$ |
| $v\ge r$ and $t\ge s$ with $0<r<s$ | $6M(r)M(s)$ |
| $v\ge s$ | $3M(s)^2$ |

For the first row choose the position of the edge, its ordered endpoints,
and a third point. In the next two rows the two qualifying edges have a
common vertex. There are three choices for its position and two ways to
assign the two roles. With equal thresholds on two positive edges, both
remaining vertices lie in the same cap. The product $M(s)^2$ already
counts both orders. These are upper bounds even in the presence of ties.

## Verifying the cap sizes

For a positive cap, heights $b,c$ relative to $x$ lie in $[a,1/2]$
with $a\ge1/4$. For a negative cap use $-x$ and $a\ge7/16$. Remove
points above height $7/8$ in that cap. At most one is removed, since
two such points have inner product at least $2(7/8)^2-1>1/2$.

In both cases $b,c\in[a,2a]$. After orthogonal projection and
normalization, the inner product is at most

$$
\frac{1/2-bc}{\sqrt{(1-b^2)(1-c^2)}}\ \le\ q_a=\frac{1/2-a^2}{1-a^2}.
$$

The partial derivative in $b$ has the sign of $b/2-c\le0$, and the
same argument applies to $c$. The [checker](wedges.py) constructs
$f=1+\sum_{i\ge1}c_i P_i^{[47]}$ with $c_i\ge0$ from the stored
integers divided by $2^{44}$. Exact Bernstein subdivision proves
$f\le0$ on $[-1,q_a]$. For $k$ projected points the sum of $f$ over
ordered pairs including the diagonal lies between $k^2$ and $kf(1)$.
Thus $M(a)=1+\lfloor f(1)\rfloor$ suffices, allowing the spare point
also on the positive side.

| Height | Degree | Cap bound |
| ---: | ---: | ---: |
| 21/64 | 16 | 46,974,954 |
| 7/16 | 10 | 4,365,065 |
| 29/64 | 10 | 2,733,938 |
| 31/64 | 9 | 1,062,347 |
| 255/512 | 9 | 741,968 |
| 1/2 | 9 | 704,175 |
| 39/64 | 5 | 9,342 |
| 41/64 | 5 | 2,839 |

## Exact accounting

Each row adds $p/((N-1)(N-2))$ on its indicated region. Zero means
that a threshold is absent. A positive $h$ tests $u\le-h$, a positive
$s$ tests $t\ge s$, and a positive $r$ tests $v\ge r$.

| $h$ | $s$ | $r$ | $p$ |
| ---: | ---: | ---: | ---: |
| 41/64 | 0 | 0 | 550,000,000 |
| 39/64 | 0 | 0 | 45,000,000 |
| 7/16 | 0 | 0 | 130,000 |
| 29/64 | 255/512 | 0 | 1,000,000,000 |
| 7/16 | 31/64 | 0 | 10,000,000 |
| 1/2 | 21/64 | 0 | 500,000 |
| 0 | 21/64 | 21/64 | 200,000 |
| 0 | 255/512 | 255/512 | 300,000,000 |

Multiply each allowance by the corresponding count bound and sum to get
$W$ (approximately 29,691.153). Overlaps are counted on both sides.
The checker adds the exact rational $W$ to the upper bound on the total
sum. On a Bernstein box it uses only allowances whose thresholds hold
throughout the box. It rounds those allowances down to the same dyadic
lattice on which polynomial upper bounds round up. The resulting total
upper bound is strictly negative. Taking subsets excludes larger codes.

## A triple that needs the extra allowance

Take $(u,v,t)=(-19/40,-3/40,1/2)$. Its Gram determinant is $887/1600$.
With the supplied coefficients the left side of (2), multiplied by
$(N-1)(N-2)$, lies strictly between 835,051,148 and 835,051,149.
The ordinary pointwise test fails here. The row with $h=29/64$ and
$s=255/512$ permits 1,000,000,000 in the same units. The test suite
recomputes the value directly from the matrices at this triple.

## Search

We used the nearly active constraints of the three-point problem to
locate clusters of triples where the polynomial was positive. The
pair of extreme edges in a cluster suggests two caps at their common
vertex. We optimized their prices together with the harmonic coefficients
and the Gram factors, using a change of basis to balance the sizes of
the polynomial evaluations. The linear programs for cap sizes were solved
separately. Only the final rational inequalities enter the proof.
