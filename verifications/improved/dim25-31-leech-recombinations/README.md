# Leech shell deformations and exchanges in 25–31 dimensions

All seven counts **match** the [26 December 2026 comparison](../../../upper_bounds/cohn_20261226.json).
The gains below are relative to the preceding registered constructions in this repository.
The starting configurations are due to S. Ma in 25D and Takhanov in 26–31D.
Each new configuration has a different number of unpaired points from its input.
An orthogonal map preserves the antipode relation, so none of these differences
can be explained by changing the basis, reflecting the points or reordering them.

| Dimension | Points | Gain here | Directions changed | Unpaired before | Unpaired after |
|---:|---:|---:|---:|---:|---:|
| 25 | 197,600 | +14 | 77,239 | 4,504 | 97,908 |
| 26 | 201,236 | +22 | 1,182 | 462 | 1,624 |
| 27 | 210,108 | +224 | 26,863 | 180 | 820 |
| 28 | 225,072 | +416 | 19,440 | 0 | 280 |
| 29 | 232,932 | +417 | 27,208 | 0 | 800 |
| 30 | 249,856 | +520 | 37,106 | 64 | 180 |
| 31 | 255,152 | +3,210 | 62,030 | 3,356 | 3,460 |

## Reproduce the results

Run from this directory with Python 3.10 or later and NumPy.

```sh
python verify.py
python verify.py --precision 64 --workers 8
python verify.py --dimension 31 --export /tmp/rays
```

The first two commands reconstruct the designs from [the data](data/),
[the ledger](claims.json) and the [Leech shell generator](../../../common/leech.py).
Either command checks all 178,065,386,526 unordered pairs across the seven designs.
The second uses binary64 for the small integral blocks. The last exports one
integer vector per line. Normalize each vector separately to obtain a unit vector.
The export selects the lower endpoint of every height interval. Some 25D integers
have nearly 2,000 bits. Converting those coordinates directly to floating point
will lose information. No input download is needed for the geometric checks.

## Construction

Begin with the 196,560 minimal vectors of the Leech lattice with squared norm 32.
Delete the indices in `omit`, double the retained coordinates in dimensions
26–31, and append zeros. The common squared norm $N$ of the integral part is
32 in 25D and 128 elsewhere. Append `lift`, the full list of other integral rows.
In 25D and 26D also include the original 3,438 and 214 exceptional directions
respectively. These are stored in primitive integer form using little-endian
base-256 magnitudes and a packed sign mask. The last operation moves a subset
of the retained shell, leaving the population unchanged.

* In 25D we kept Ma’s exceptional directions and found 77,239 equatorial
  sites with enough room to move. The construction uses 486 height levels.
* In 26D we first applied the [172-row exchange](../../../research/26-30-switch-families-20261212/)
  from `contacts26.npz` and then chose 1,010 sites with admissible tail directions.
* In 27D we started with a member of the [earlier frame family](../../../research/25-27-centres-and-frames-20261212/).
  In 27–31D we repeatedly compared the mutable part with a signed image.
  Transformations included tail sign changes and transpositions, negation on
  the octad with zero-based indices 0, 2, 4, 5, 6, 10, 11, 23 and full negation.
  After removing common rows, put an edge between incompatible rows from
  opposite sides. A maximum bipartite matching identifies exchanges. When the
  matching is perfect, selecting a row forces the matched partners of all its
  neighbors. Taking a closed set of these implications replaces exactly as many
  rows as it removes. Combining such choices kept large changes in the layer.
  In 28D a further eight equatorial rows have independent height intervals.

The saved directions determine the result. The checker verifies the final
geometry directly, including interactions with the rows held fixed in the search.

## Independent height intervals

For each marked row replace $(x,0)$ by $(x,tv)$, where $v$ is the stored nonzero
integer tail of length at most 2. Choose $t$ independently in
$[2^{-k},(5/4)2^{-k}]$. Here $k=6+4c$ in 25D and $k=5+4c$ in 26D and 28D,
with $c$ the stored color. All products below are evaluated before normalization
unless stated otherwise.

* The starting integral products are at most $N/2$. For a strict inequality
  the slack is at least 1. A tail has length at most $5/64$ and
  $(5/64)\sqrt{128}<1$. This covers both a single move and two moves.
* Against a stationary integral row at contact, the product of the new tail
  with the stationary tail is checked to be nonpositive.
* Two moving sites at contact must have different colors. If their new tail
  lengths are $a\ge b>0$, then $b/a\le 5/32$. The product is at most
  $N/2+ab$. The required squared inequality reduces to
  $N(a^2+b^2-4ab)\ge 3a^2b^2$. It follows from $4ab\le a^2$ and $N>3a^2$.

For an exceptional ray, a move changes the unit vector by at most
$\lVert tv\rVert/\sqrt N < 2^{-k}$. We bound the original cosines as follows.
Let $S=2^{23}$. Truncate each coordinate of $S$ times the unit vector towards
zero by integer square roots. The truncated length is at most $S$ and the
error is less than $\sqrt{26}$. The error in the dot product divided by $S^2$
is therefore less than $13/S$. For $k<60$ the verifier checks the stronger
cutoff $1/2-13/S-2^{-k}$ directly. Otherwise a truncated product below
$1/2-13/S$ leaves more than enough room since $2\sqrt{26}<12$.

For every close pair use arbitrary-precision integers. With raw product $p$
and product of squared norms $D$, the exact test is $p\le 0$ or $4p^2\le D$.
For a moving site with positive $p$ in this fallback, require
$D-4p^2\ge 2^{-48}D$. This leaves a cosine margin of at least $2^{-50}$.
All small integral block products and all their partial sums have absolute
value at most 128 by Cauchy–Schwarz. The truncated products have the analogous
bound $2^{46}$ and use binary64. Both operations are exact in their chosen
formats on ordinary IEEE CPU BLAS.

Each moving tail starts with a positive first nonzero entry and has length
strictly between 0 and 1. This separates its antipode from every other moved
row and from integral rows. The checker compares opposite projected directions
with the exceptional rays and excludes the whole interval of possible tail
ratios. Stationary 25D equator points have zero tail. In 26D the exceptional
squared norms multiplied by $N$ are nonsquares, excluding rational proportionality
to any stationary integral row. Thus counting unpaired directions can be done
separately in these parts.

## How much freedom remains

In 25D the 77,239 moves remove **271,056,389 exact contacts** at 60 degrees.
Of these, 77,996,275 join two moving points and 193,060,114 have one moving
endpoint. In 26D and 28D the final height changes alone remove 4,505,559 and
30,408 integral contacts respectively. The checker counts each affected
integral pair once by putting the marked rows first. All inequalities involving
these rows become strict.

Consequently each moved point can vary in a full open neighborhood on the
unit sphere. For an explicit conservative radius in chord distance use
$2^{-\max(55,2k+14)}$ at each site. At a former contact involving one or two
moves, put $a$ equal to the larger tail length and $b=0$ for a stationary
partner. The squared gap $D-4p^2$ for a positive product is at least
$Na^2/4$, by the estimate above. As $D<2N^2$, the cosine margin exceeds
$a^2/(32N)$. A strict integral pair starts with raw slack at least 1
and the tail changes its product by at most $5\sqrt{128}/64<0.89$.
The exceptional-ray bounds leave more than $2^{-51}$ after the moves.
In every case the sum of the allowed radii is smaller than the margin.
The smallest radii are extremely small, so this statement concerns exact
directions.

The stationary rows span the ambient space. The verifier checks a nonsingular
second moment modulo 1,009, using the equator and one transverse ray in 25D.
An orthogonal map into any fixed target configuration has only finitely many
possible images for a stationary basis. Thus quotienting by isometries leaves
the full number of local real parameters, **1,853,736** in 25D, **25,250** in
26D and **216** in 28D.

## Discrete families

In 27D, 29D, 30D and 31D, let $U$ be the points without antipodes.
Connect two vertices of $U$ if their product is strictly below $-64$.
A whole component can be negated. A balanced bipartite component $A\cup B$
can also be replaced by $A\cup(-A)$. Within $A$ the lower product bound
is $-64$. Between different components the same bound holds. Already paired
points are compatible with both signs of every point. These observations prove
that all choices coexist. See also Takhanov’s [component switches](https://github.com/k-nic/KissingNumbers/blob/c532a4d478076fa2c3eabc0fdc120cc8911d8343/version6/certificates/families.py).

The following lower bounds count **isometry classes**, using only some of the
available switches. The exact integers are in [claims.json](claims.json).

| Dimension | Fixed unpaired vertices | Switchable components | Types | At least this many classes |
|---:|---:|---:|---:|---:|
| 27D | 112 | 32 | 23 | 4,353,564,672 |
| 29D | 144 | 41 | 19 | 238,878,720 |
| 30D | 112 | 17 | 14 | 55,296 |
| 31D | 1,536 | 143 | 106 | $10^{50}$ |

Keep all nonbipartite components fixed. Also fix components of size 16 in
27D and 30D and of sizes 64 and 80 in 29D. This set of anchors can be
recognized after every switch. Negating a component preserves its graph and
pairing it removes precisely that component from $U$.

Label each anchor by its sorted row in the anchor Gram matrix. For every
remaining component, record the multiset of sorted internal Gram rows. Also
record, for each vertex, its products with anchors sorted separately within
each label, then take the multiset over the component. Compute this second
signature for both signs. The internal invariant and the unordered pair of
signatures define a type. Every orthogonal map preserves these types and the
multiplicities of the observed signatures. For $n$ components of one type,
equal signatures give $n+1$ possible surviving counts. Distinct signatures
give $(n+1)(n+2)/2$ choices of the two surviving counts. Every combination
is attainable. Multiplying across types gives the certified lower bounds.

## Optional input comparison and credit

[compare.py](compare.py) checks the source digests in [claims.json](claims.json),
the unchanged exceptional directions, the number of replacements and the
original antipode counts. To run it, save the following inputs as `d25.npz`
through `d31.npz` in a separate folder and run `python compare.py /path/to/folder`.
The original files and the encoded designs in `data/` have different formats.

* [25D, S. Ma, LLMCoSolver](https://github.com/seanmamasde/llmcosolver/blob/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses/d25.npz), building on earlier constructions of Takhanov and Kravatskiy.
* [26D, Takhanov v3](https://github.com/k-nic/KissingNumbers/blob/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates/dim26/coordinates26_201236.npz).
* [27D, Takhanov v1](https://github.com/k-nic/KissingNumbers/blob/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1/certificates/data/d27_coordinates.npz), also [archived here](../../../research/dim27_discrete_20261121/data/d27_coordinates.npz).
* [28D, Takhanov v4](https://github.com/k-nic/KissingNumbers/blob/4d5d41f36788a476bc7b8314aab6ef46b98d24c1/version4/certificates/dim28/coordinates28_225072.npz).
* [29D, Takhanov v7](https://github.com/k-nic/KissingNumbers/blob/c532a4d478076fa2c3eabc0fdc120cc8911d8343/version7/certificates/dim29/r29_232932.npz).
* [30D, Takhanov v6](https://github.com/k-nic/KissingNumbers/blob/9478341e6dc8777b125f2e775f434b6d917e3d46/version6/certificates/dim30/r30_249856.npz).
* [31D, Takhanov v6](https://github.com/k-nic/KissingNumbers/blob/9478341e6dc8777b125f2e775f434b6d917e3d46/version6/certificates/dim31/r31_255152.npz).
