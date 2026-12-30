# Upper bounds from consistent counts of local configurations

**30 December 2026.** We lowered 43 entries from December 29
without fitting new polynomials. The starting values come from the
[refined certificates in 25–48D](REFINED.md) and the [December 29
height calculations in 49–96D](LAYERS.md). Six changes come from testing the same
matrices at smaller cardinalities. The other 37 use the fact that a single
list of neighbors must satisfy all the counts for nested caps. All bounds
are for unrestricted spherical codes. The [current table](EXTENDED.md) and
[LP comparison](PFENDER.md) cover 87 dimensions from 9 to 96, omitting 24.
The sharp 24D polynomial is a separate control.

| Dimension | December 29 | December 30 | Decrease |
|---:|---:|---:|---:|
| 41 | 75,150,848 | 75,150,845 | 3 |
| 42 | 106,220,635 | 106,220,632 | 3 |
| 45 | 304,894,000 | 304,893,999 | 1 |
| 46 | 428,863,107 | 428,863,104 | 3 |
| 47 | 598,416,566 | 598,416,563 | 3 |
| 48 | 834,570,813 | 834,569,616 | 1,197 |
| 72 | 2,545,567,277,226 | 2,545,567,277,222 | 4 |
| 89 | 601,597,427,012,275 | 601,597,407,418,662 | 19,593,613 |
| 90 | 826,134,009,232,537 | 826,133,989,954,386 | 19,278,151 |

These are all changes below dimension 49 and three examples above it.
[All 48 higher-dimensional rows](ranked.csv) include controls. The largest
relative decrease from December 29 is about **0.0001434% in 48D**.
The changes establish neither optimality nor external priority.

## From local inequalities to a global bound

Let $X$ consist of $N$ unit vectors, with distinct inner products at most
$1/2$. Sample an ordered tuple of distinct points uniformly. Its first
$k$ points $A$ have the uniform distribution on ordered $k$-tuples.
Given $A$, every completion $B$ of length $l$ has probability $1/M$,
where $M=(N-k)(N-k-1)\cdots(N-k-l+1)$.

**Counting identity.** If $\sum_B C(A,B)\le K(A)$ for every $A$, then
for every nonnegative weight $w$ on the first $k$ points,

$$
\mathbb E\big[w(A)\{K(A)-M C(A,B)\}\big]\ge0 .
$$

Indeed the conditional mean is the weighted slack of the local inequality.
Averaging over the possible positions of $A$ preserves this sign. Two
orders of summation over the same tuples give the same total. This permits
a lower estimate from one choice of root and an upper estimate from another.

| Fixed data | Completions | Local information |
|---|---|---|
| A point | Another point | [Cap counts and the squared-height sum](BANDS.md) |
| An edge | A third point | [Bisectors](BISECTORS.md), [common neighbors](COMMON.md), [adaptive counts](ADAPTIVE.md) |
| A point | Two other points | [Projected positive kernels](COUPLED.md) and [near-contact counts](BANDS.md#neighbors-near-contact) |
| A point | Three other points | [Projected neighborhood inequalities in 9D](NEIGHBORS.md) |

The independent input is positivity of Gegenbauer kernels, also after
projection. The identity specifies how to combine their diagonal and
off-diagonal contributions with local counts. In 9–48D we contradict
nonnegative mean by a sign check on each feasible Gram triple. In
49–96D we interchange the root and the opposite edge in the near-contact
sum and bound the remaining contribution per root.

## Fixed matrices

For $9\le n\le48$, $n\ne24$, set $m=N-1$. Use the [rooted kernel](COUPLED.md)
$W$, its average $S$ over the three roots, $D(u)=W(u,u,1)$, and the pair
polynomial $B$ with nonnegative Gegenbauer coefficients. A bar denotes
the average over the three edges. Splitting off the diagonal gives

$$
F_N=\frac{(m-1)S+\overline D}{m}+\overline B+\frac{B(1)}m.
$$

This has nonnegative mean. In dimensions 9–23 the stored prices add
the symmetrized local inequalities above. Write $G_N$ for the result.
The checker proves $G_N\le-2^{-30}$ on $-1\le u,v,t\le1/2$ with
$1+2uvt-u^2-v^2-t^2\ge0$. This excludes $N$ points and all larger
sets by taking subsets.

In dimensions 25–48, $G_N=F_N$. Positivity of each two-by-two rooted
matrix gives $2W(u,v,t)\le D(u)+D(v)$. Hence $\overline D\ge S$.
The coefficient of $1/m$ in $F_N$ is $\overline D+B(1)-S\ge0$.
This makes it possible to search for the smallest excluded size with
these matrices. We retain the [original blocks](refined.json), replace
$N$ in [six rows](reused_25_48.json), and recompute every diagonal
and tensor coefficient. We use one more input bit for these targets,
still within the checker's original 114-bit magnitude limit. In 41D
the coarser enclosure left a box unresolved at the new target.

### What fails when a term is removed

[Exact rational witnesses](obstructions.csv) test the sign at a single
feasible triple for each change. Divide each of the last three columns
by the denominator. The [point evaluator](ablation.py) uses the Gegenbauer
recurrences directly, independently of Bernstein subdivision.

| Modification, with all other terms fixed | Dimensions | Positive counterexamples |
|---|---|---:|
| Remove the pair term including its diagonal | 9–23 and 25–48 | 39 |
| Remove the rooted term including its diagonal | 9–23 and 25–48 | 39 |
| Remove respectively the basic bisectors, finite counts, common-neighbor ramps, adaptive ramps or finer bisectors | 9–23 | 5 × 15 |
| Remove both projected neighborhood terms | 9 | 1 |
| Try to exclude $N-1$ with the full expression | 9–23 and 25–48 | 39 |

In all 154 deletion tests the original value is at most $-2^{-30}$ and
the modified value is strictly positive. For the 39 cardinality tests
we recompute all size-dependent terms. In 25–48D monotonicity now rules
out every smaller target for these fixed matrices with this sign test.
The triples are local obstructions to a proof. They need not extend to
codes of the indicated size. Other coefficients, prices or proof
families could do better.

### Shorter coefficients

The `--compact` replay uses [a deterministic reduction](coupled.py).
Drop a global matrix if the sum of absolute entries, counting both
triangles, is at most $2^{-40}$. Round the others to the nearest multiple
of $2^{-48}$ and add $\lceil s/2\rceil$ such units to the diagonal of an
order-$s$ block. The shift covers the maximum absolute row sum of the
rounding error. Drop pair coefficients at most $2^{-40}$ and round the
others on the same grid. Leave the prices and local 8D blocks unchanged.

This leaves **1,019 of 1,415** nonzero global blocks and **2,412 of 2,552**
nonzero pair coefficients. All 39 bounds pass a fresh exact check of
positivity and the full sign domain. The archive keeps the original
numbers for historical replay. The 48 fractional bits refer to the
global coefficients, independently of the internal subdivision precision.

The same rational counterexamples pass on both coefficient grids.

## Nested cap counts

In 49–96D keep the [December 29 polynomials](layered_49_96.json.xz).
For each root, the [residual calculation](BANDS.md#continuous-comparison-and-integer-rounding)
assigns a nonnegative upper score to each interval of inner products.
One cap may already contain the points counted in another interval.

**Rank lemma.** Number the intervals in order of decreasing absolute
height. Suppose their populations $k_i$ satisfy
$\sum_{j\le i}k_j\le C_i$ and their scores are bounded by $V_i\ge0$.
Put

$$
c_0=0,\qquad c_i=\min_{j\ge i} C_j,\qquad v_i=\max_{j\ge i} V_j .
$$

Then for any $\epsilon\ge0$,

$$
\sum_i k_i(V_i-\epsilon)_+
\le \sum_i(c_i-c_{i-1})(v_i-\epsilon)_+.
$$

Indeed a point of rank greater than $c_{i-1}$ must belong to interval
$i$ or later. Pad unused ranks with zero. This also gives the exact
maximum under the prefix constraints alone. Assign each group of ranks
to an interval attaining its suffix maximum. Moving ranks to later
intervals preserves every prefix constraint.

Apply the lemma separately for each sign and each of the strips
$[1/8,1/4]$, $[1/4,9/20]$, $[9/20,1]$ in absolute height. Assign a
shared endpoint once, using the [closed threshold convention](BANDS.md#continuous-comparison-and-integer-rounding).
Ignore pieces with zero score. A prefix ending at minimum height $h$
in either of the first two strips has all heights in $[h,2h]$.
In the [cap projection](BANDS.md#projecting-a-cap) the derivative in
$u$ has sign $u/2-v\le0$ throughout that range. Thus the same cap
polynomial counts the entire prefix. In the last strip use the whole-cap
bound, including the possible extra point above $7/8$ for the negative
pole if $h\le1/2$. Positive products never exceed $1/2$.

Let $T$ be the sum of the right sides above. Take $\epsilon$ at least
the largest score on a piece without a cap bound. Each root pays at
most $(N-1)\epsilon+T$. With the constant cost $A=f(1)+G+Q_0M^2$
of [the original proof](BANDS.md), the result is

$$
N\le A+(N-1)\epsilon+T,\qquad
N\le\frac{A+T-\epsilon}{1-\epsilon}\quad(0\le\epsilon<1).
$$

The second expression is fractional linear between score breakpoints.
The checker evaluates the permitted left endpoint and every larger
breakpoint below one. This argument alone lowers **33** integers at
the original 16 layers.

## Two coordinates of a common neighbor

The next step uses the geometry of the [adaptive counts](ADAPTIVE.md).
For an edge $y,z$ of product $t\le r\le1/2$, let a common neighbor $x$
have products $u,v\in[a,1/2]$, with $a\ge49/100$ and mean
$s=(u+v)/2\ge b\ge a$. Common neighbors require $t>-1$. Along the
orthogonal directions of $y+z$ and $y-z$ its coordinates in absolute
value satisfy

$$
p=\frac{u+v}{\sqrt{2(1+t)}}\ge H=b\sqrt{\frac{2}{1+r}},\qquad
z_0=\frac{|u-v|}{\sqrt{2(1-t)}}\le 1/100.
$$

Set $d=\min(2(b-a),1-2b)/\sqrt{2(1-r)}$.
Since $|u-v|\le\min(2(s-a),1-2s)$, we have
$z_0\le d+\sqrt3(p-H)$. Indeed the numerator can increase by at
most $2(s-b)$, and $\sqrt{(1+t)/(1-t)}\le\sqrt3$.
For $H^2>1/2$ retain the first cap bound, with at most one point
at equality $H=1$ and none above one.

Suppose $H^2\le1/2$. Write $z$ for $z_0$ in the following calculation
and $P,Z$ for the coordinates of a second neighbor. If a perpendicular
residual vanishes, $p\ge\sqrt{1-10^{-4}}$ and $pP-zZ>1/2$, ruling out
any second neighbor. Otherwise the normalized residual product is at most

$$
R(p,z;P,Z)=\frac{1/2-pP+zZ}{\sqrt{(1-p^2-z^2)(1-P^2-Z^2)}} .
$$

Compare $(p,z)$ to $(H,\min(z,d))$. On the segment from the latter
to the former the slope $z'$ lies in $[0,\sqrt3]$ unless the points
coincide. With $P,Z$ fixed the derivative of $R$ has the sign of

$$
(1/2+zZ)p-P(1-z^2)+z'\{Z(1-p^2)+z(1/2-pP)\}.
$$

Since $H>0.56$, this is at most
$0.5001-0.56\cdot0.9999+2(0.01+0.005)<0$.
Apply the comparison to both neighbors. The upper numerator
$1/2-H^2+d^2$ is nonnegative. The denominator is at least $1-H^2-d^2$.
Hence the product is at most

$$
q=\frac{1/2-H^2+d^2}{1-H^2-d^2}.
$$

Use the [cap polynomial checker](cap_polynomials.py) in dimension $n-2$
with this upper product, taking the smaller of the resulting count
and the first projection count. Its input parameters are $n-1$ and
$(1/2-q)/(1-q)$. Use the actual upper end $r$ of the piece, even
when the old count interval extends farther.

## A common edge product for all layers

For $t\ge-1/8$, the [height lemma](LAYERS.md#bounding-the-product-from-the-mean-height)
bounds a projected score with $s\le h$ by

$$
H_h(t)=\max\big(\{0\}\cup\{Q(p):p_h(t)\le p\le p_a(t)\}\big),
\qquad p_h(t)=\frac{t-h^2}{1-h^2}.
$$

Use the two-coordinate count at successive mean thresholds. If at most
$c$ neighbors have mean at least $h$, every rank beyond $c$ has
score at most $H_h(t)$. At the final threshold $1/2$ that score
bound applies to every remaining rank. Each group uses the same $t$.

On a piece, the moving endpoints and an upper constant for zero and the
applicable stationary values give three polynomial choices per group.
We use the [stationary enclosure test](LAYERS.md#keeping-the-pair-polynomial-in-the-maximum).
In a common Bernstein degree, take the componentwise maximum of the
three vectors of upper ordinates. This dominates every choice because the
Bernstein basis is nonnegative. Multiply by group size and add all groups
to the pair polynomial **once**. Bound that polynomial from above by
subdivision. We can tighten it by splitting all choices together and
taking the larger of the two child bounds. A dominating choice may be
folded into the pair polynomial immediately. The stopping tests in
[ranks.py](ranks.py) only control the amount of refinement. Each return
uses a proved upper bound. The original one-layer majorant remains available.

## Controlled comparisons

The [study](study.py) starts each row with the same stored coefficients.
The first four entries in each row of [the results](ranked.csv), after
the dimension, all use 16 layers.

| Calculation | Integers below December 29 |
|---|---:|
| December 29 procedure | 0 |
| Shared counts of residuals | 33 |
| Also use the two-coordinate count on each piece | 37 |
| Also count the layers with that projection and maximize jointly | 37 |
| Choose the best integer over the tested layer counts | 37 |

In the third row the secondary layer counts still use the earlier
projection. The fourth row saves a further integer or more in seven
dimensions and costs one in 95D because the enclosures differ. The
final choice improves eight entries over that row. We tried
$1,2,4,\ldots,2048$ equal layers and chose the smallest number attaining
the best integer. Five rows need only one layer in this test, 17 use
two and 17 use four. Four rows select the largest tested count, so this
experiment does not establish convergence.

With the selected layer count, remove each type of term separately
and recompute the full bound. Omitting the near-contact band worsens all
48 integers. Omitting the almost-antipodal cap prices worsens all 40 rows
that use them. Removing the squared-height term worsens all 19 rows
with positive price. The other rows are unchanged. These controls
measure the contribution of the terms with the remaining coefficients
fixed. The separate [comparison with one Pfender function](PFENDER.md)
applies to an entire class of LP bounds of arbitrary degree.

## Replay

From the repository or archive root with Python 3.10+ and a C++17 compiler
supporting signed 128-bit integers, choose a worker count suitable for
the machine. Only the first two commands need the compiler.

~~~sh
python -B -S -m upper_bounds --jobs 8
python -B -S -m upper_bounds --compact --jobs 8
python -B -S -m upper_bounds.ablation
python -B -S -m upper_bounds.study --jobs 8
python -B -S -m upper_bounds.pfender
python -B -S -m unittest upper_bounds.test_synthesis
~~~

Both full runs check the current integer table and the strict comparisons
in [pfender.csv](pfender.csv). The ablation command tests all 193 triples
on both grids. The study recomputes 18 variants in each of 48 dimensions
and checks every entry in [ranked.csv](ranked.csv). Use `--before-ranks`
with the main driver to recover the December 29 targets. Supply dimensions
9 through 96 explicitly to include the sharp 24D control.
