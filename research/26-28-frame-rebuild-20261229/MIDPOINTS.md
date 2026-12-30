# Can we add one point with a midpoint projection?

Fix every row of each of [code26.npz](code26.npz), [code27.npz](code27.npz)
and [code28.npz](code28.npz). We rule out a single extra point with first
24 coordinates $(u+v)/2$ for **any two distinct vectors** $u,v$ of the
standard Leech shell and an arbitrary real tail $x$ of the required length.
We use the scale of the [square replacement proof](PROOF.md). This result
concerns the three specified files. Other projections and simultaneous
replacements remain open.

## Reducing the search

The squared tail length is $(128-u\cdot v)/2$. The poles
$\pm 8e_i\pm 8e_j$ impose $|x_i|+|x_j|\le8$ for every $i\ne j$.
Let $a$ be the largest absolute coordinate and $d$ the tail dimension.
For $a\le4$ the squared length is at most $16d\le64$. For $a\ge4$
it is at most $a^2+(d-1)(8-a)^2$. This strictly convex function on
$[4,8]$ has maximum 64 at an endpoint.

Equality is possible only on the axes $\pm8e_i$ and, for $d=4$, at
$(\pm4,\pm4,\pm4,\pm4)$. Each such tail occurs in 48 rows of the
corresponding file. Their heads are closed under negation and span the
first 24 coordinates. Compatibility with them forces the new head to
vanish, although its squared length must be 64.

The shell's inner product spectrum now leaves $u\cdot v=32$ or $64$.
[audit.py](audit.py) checks divisibility of the inner products by 32 and
the upper bound 64 for distinct points. The midpoint has inner product
greater than 64 with each endpoint, so both endpoints must be absent
from the equator.

## Projection bounds

For each tail $t$ consider the existing pairs of rows $(w,t),(w,-t)$.
Maximize over the corresponding heads to define

$$
c(t)=64-\max_w \frac{(u+v)\cdot w}{2}.
$$

We require $|x\cdot t|\le c(t)$. A negative value of $c(t)$ excludes
the candidate. For each squared length $m\in\{32,64\}$ choose one
representative of each antipodal pair of tails to form $T$. In the
supplied files these representatives satisfy

$$
\sum_{t\in T}tt^\top = \frac{m |T|}{d} I.
$$

Consequently $\sum_{t\in T} c(t)^2\ge m|T|\|x\|^2/d$. We can also apply
this test to any orthogonal basis drawn from the tails of a given length.

[probe.py](probe.py) checks the input conditions, including both signs
and the matrix identities, and tabulates the products $u\cdot w/16$.
They are integers of absolute value at most six. For each $t$ there is
at least one antipodal pair of heads, so padding the table with zeros
preserves the maximum. [probe.cpp](probe.cpp) computes the integer
constraints and tests both sums of squares for every pair.

| Dimension | Missing equatorial points | Pairs with product 32 | Pairs with product 64 | Pairs passing both tests |
|---:|---:|---:|---:|---:|
| 26 | 4,542 | 2,208,357 | 379,381 | 413 |
| 27 | 13,248 | 20,856,320 | 2,835,494 | 0 |
| 28 | 25,880 | 81,446,656 | 10,599,792 | 256 |

In 28D the orthogonal basis tests exclude all 256 remaining pairs.
In 26D each of the 413 pairs requires a tail of squared norm 32 with
both coordinates at most four in absolute value. This leaves four tails
$(\pm4,\pm4)$. Checking the fixed integer rows leaves 698 candidate points.
At least one of the 190 long rays excludes each of them. For a positive
dot product with a ray $r$, we certify the violation by comparing the
square of the dot product with $32\|r\|^2$ using exact arithmetic.
