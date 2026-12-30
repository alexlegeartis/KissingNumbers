# Ternary phases in 86–88D and 90D

| Dimension | Earlier count | Lower bound | Gain |
|---:|---:|---:|---:|
| 86 | 8,009,440,206 | **8,033,409,760** | +23,969,554 |
| 87 | 8,161,875,776 | **8,186,967,312** | +25,091,536 |
| 88 | 13,361,878,540 | **13,448,341,516** | +86,462,976 |
| 90 | 21,956,429,442 | **22,257,594,908** | +301,165,466 |

Run [verify.py](verify.py) in this directory with Python 3.10+ and a C++17
compiler. [block.py](block.py) independently verifies the restricted 87D
bound below. Both scripts build in temporary directories.

```sh
python3 -B verify.py
python3 -B block.py
```

## Phase codes and the inherited Pless constructions

Both distance-five phase codes are due to **Benjamin Meadows**. See the
[ternary tables](https://aeb.win.tue.nl/codes/ternary-1.html) and the
[length-15](https://github.com/elder-plinius/V3R1T4S/tree/main/known-knowns/brouwer-qary-unrestricted-a3-a4-a5/2026-12-09-benjamin-meadows-fba75cd6)
and [length-12](https://github.com/elder-plinius/V3R1T4S/tree/main/known-knowns/brouwer-qary-unrestricted-a3-a4-a5/2026-12-11-benjamin-meadows-b9bd29b7)
certificates. The generator and representative files in [qr90/](qr90/)
specify 10,206 and 756 words. The replay expands both sets, checks their
digests and compares every pair. The longer code consists of 14 cosets of
a ternary $[15,6,5]$ code.

For 86–88D inherit the marked geometries and outer histograms in
[86–87D](../dim86-87-remarked-square/) and [88D](../dim88-full-pless-chord-marks/),
the [plane trades](../dim86-87-90-rotated-plane-trades/) and the
[7,906-phase counts](../dim86-90-qr-pless-phase7906/). If $n_j$ outer words
of weight 15 occupy $j$ ordinary triangle planes, the gain is

$$n_{15}(10206-7906)+n_{12}(756-729).$$

The pairs $(n_{15},n_{12})$ are $(9446,83102)$, $(9440,125168)$ and
$(37392,17088)$. Changing a phase on one fixed outer word adds squared
distance nine per changed symbol. The minimum of five suffices. Products
with other layers use the same phase-independent bounds as before. This
part of the replay checks the substitution and its arithmetic, inheriting
the unchanged parent geometry.

## A direct 90D construction

[qr90/verify.cpp](qr90/verify.cpp) constructs the extended ternary quadratic
residue code $Q$ of length 48, checks a systematic generator $[I\mid R]$
with $RR^\mathsf{T}=-I$ and verifies the inverse of $R$. It generates words
with either half of weight at most seven. This covers every word of weight
below 15 and each of weight 15 exactly once. The minimum is 15. Of 415,104
words of weight 15, 130,944 have zeros on the first three sites.

Shorten there to obtain a code of dimension 21 in 45 positions. In each
of 45 orthogonal planes let $t_i$ be the vertices of a centred unit
equilateral triangle. Put $h_j=t_j-t_{j-1}$ with indices modulo three.
Each $h_j$ has squared norm three and $|\langle t_i,h_j\rangle|\le3/2$.

* Map each shortened word to a product of the triangles and include its
  negative. For distinct words the product before the overall signs is
  $45-3d_H/2$, between $-45/2$ and $45/2$. This gives $2\cdot3^{21}$ points.
* On every weight-15 word place signed roots $h_j$ in increasing support
  order, with minus for outer symbol two. The 10,206 phase words give the
  indices $j$, translated separately for each outer word as needed.
  Different outer words contribute squared separation at least three on
  each differing site. Different phases on the same word contribute nine
  on at least five sites. Both layers have squared radius 45 and the
  absolute mixed product is at most $15(3/2)$.

These two layers alone give **22,257,120,870** points.

### Marked words of weight 16 after deletion

[rails.bin](qr90/rails.bin) specifies 1,793 word-phase pairs and translations
for the weight-15 layer. A marked word has weight 18 in $Q$ and prefix
$(0,1,2)$. Deleting the prefix gives $v$ of weight 16. Place signed roots
with a constant phase $j$ and include the antipode. The squared radius is
48. For two records with $C$ equal and $O$ opposite common signs the product
is $3(C-O)$ at equal phases and $-3(C-O)/2$ otherwise. All absolute products
are checked against 24.

The dense trits maximizing the product on the support of $v$ are $j$ on
positive sites and $j-1$ on negative sites, interchanged for the other
overall sign. Both patterns have nonzero syndrome against $v$. Shortened
words are orthogonal to $v$ by self-duality, so the product loses at least
$3/2$ and is at most $45/2$.

Against a zero-prefix word of weight 15, distances in $Q$ are multiples
of three. Distance at least 18 leaves at least 16 differences. At distance
15 the baseline squared separation is $13\cdot3=39$. It increases by nine
if an equal-sign position uses a different phase or an opposite-sign
position uses phase $j$. The checker verifies the translations against
both signs over 153,068 close incidences. This leaves 3,586 points from
the [earlier marked layer](../dim89-96-heads-and-rows/), replacing 9,320.

### Small supports

[qr90/support.py](qr90/support.py) reconstructs the
[square supports](../dim90-91-a2-rotated-square/). With a reference planar
root at zero degrees, place all 128 even signings on the two axes at
−30° and 60° with magnitude $1/\sqrt2$ on each axis in each of 3,465
quadruples. Keep the $D_{90}$ roots except four signed pairs of first
axes on each of 990 plane pairs. Use the [plane trades](../dim86-87-90-rotated-plane-trades/)
with 16 even signings at 150° on each of 864 five-sets and eight signings
at 165° on each of 131 triples.

Distinct quadruples or distinct five-sets meet in at most two places,
and distinct triples in at most one. On identical supports the sign rules
give two mismatches for squares and five-sets and at least one for triples.
The square–five, square–triple and five–triple product bounds are
$3/\sqrt2,\sqrt3,2\cos15^\circ$. Against a remaining root the bounds are
$\sqrt2,1,\sqrt{3/2}$. Against the sparse layers use
$4\sqrt3\cos15^\circ,15/2,3\sqrt3$ and $2\sqrt3$ for the roots.
The unit triangles give smaller bounds. All meet the angle condition
after normalization. The total is $22257120870+3586+470452=22257594908$.

## Restricted 87D obstruction

Use the [two-sided QR construction](../dim86-87-axial-pless/) with
39 triangle planes and nine marked symbols in a nine-dimensional head
of squared norm six. At marked distance $h$ the usual sufficient upper
bound on the head product is $6-3h/2$. For the opposite sign the body
product is at least $39-3(3\lfloor(39+h)/3\rfloor-h)/2$. The two tests
force equality in the head bound for $6\le h\le8$ and exclude $h=9$.

Keep four independent binary chords with entries $\pm\sqrt3/2$ and take
their Cartesian product with $F\subset\mathbb F_3^5$ carrying arbitrary
heads in five dimensions of squared norm three. Varying the four chords
from identical to opposite gives a Gram matrix $G$ for these heads divided
by $3/2$. Its diagonal is two. At distances 1, 2, 3 and 4 the entries are
respectively at most one, zero, minus one and minus two.

A distance-four pair gives opposite heads. Adding the two upper bounds
shows that distances to a third word sum to at most four. The fifth symbol
is fixed and the other positions are binary, giving at most 16 words.
At diameter two, fix a distance-two pair. A word differing off their two
sites changes just one outside symbol and is mixed on the first two.
There are at most six such words plus nine with no outside change.
If both mixed types occur, their outside changes must coincide. Diameter
one allows at most three words.

At diameter three fix 00000 and 11100. [block.py](block.py) enumerates 109
maximal families of size at least 17 and feeds all 24,183,734 subsets of
size 17 containing that pair, counted with multiplicity, to
[block.cpp](block.cpp). Three tests exclude every case.

1. Three mutually distance-three vectors sum to zero. Their products with
   any fourth vector must sum to zero, fixing any unknown entry or giving
   a contradiction. This rejects 20,912,526 cases.
2. Vectors sharing a distance-three neighbour have product at least −1 by
   projection onto that neighbour. This and Cauchy bound the sum of squares.
   Rank at most five requires $5\sum G_{ij}^2\ge34^2$, excluding 3,183,446.
3. A determined minor of order six nonzero modulo 101 excludes 87,762.

Four binary chords and a fixed symbol attain $|F|=16$. The resulting
256-label limit is specific to this product and these body estimates.
