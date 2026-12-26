# Five-block constructions in 39 and 40 dimensions

The lower bounds are **885,964 in 39D** and **1,270,640 in 40D**. They exceed
[S. Ma’s results](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing#dimensions-covered-by-cohn)
in the [26 December 2026 table](../../../upper_bounds/cohn_20261226.json)
by 44,984 and 58,240. The 39D bound adds 44,216 to the
[earlier 841,748](../dim39-signed-octad-exchanges/).

| Dimension | Dense points | Signed octads | Stars | Roots | Total |
|---:|---:|---:|---:|---:|---:|
| 39 | 393,216 | 3,812 × 128 | 245 × 16 | 223 × 4 | **885,964** |
| 40 | 655,360 | 4,765 × 128 | 280 × 16 | 220 × 4 | **1,270,640** |

Run `python verify.py` here with Python 3.10 or later. This offline replay
uses the standard library, [seeds.json](seeds.json) and [claims.json](claims.json).
All comparisons are integral. The construction proves existence. Optimality is open.

## Constructing the octads

Index the coordinates by $8b+j$, with five blocks $b=0,\ldots,4$ and eight
labels $j=0,\ldots,7$. A mask has bit $i$ set for each selected coordinate
$i$. The [verifier](verify.py) lists the 27 octad masks in two groups.
In each case act by cyclic shifts of the blocks and the same permutation
on labels in every block. A generator lists the images of labels in order.

* On the 11 masks in `CORE`, the permutations in `LARGE` generate a group
  of order 168. The orbit sizes are 5, four times 70, twice 280 and four
  times 840. These give 4,205 octads.
* On the 16 masks in `EXTRA`, use the order-seven permutation in `SMALL`.
  Each orbit has 35 elements. These give 560 more octads.

The search first enumerated orbits of eight-sets under the group of order
840. It kept the 2,844 orbits in which distinct sets share at most four
coordinates. A weighted clique search joined compatible orbits, with the
orbit size as weight. One 4,205-octad solution left 1,680 individual
eight-sets available in two orbits of size 840. Reducing the label group
to order seven let us keep one third of them. The resulting 4,765 octads
also give a binary constant-weight code of length 40, weight 8 and
minimum distance at least 8.

| Sorted block occupancies | Ma’s 40D octads, in units of 128 points | Here |
|---|---:|---:|
| 8 | 5 | 5 |
| 4, 4 | 280 | 280 |
| 4, 2, 2 | 560 | 2,240 |
| 4, 1, 1, 1, 1 | 1,680 | 0 |
| 2, 2, 2, 2 | 1,800 | 2,240 |
| Total | 4,325 | 4,765 |

This removes the entire 4,1,1,1,1 layer used in the
[earlier conditional bounds](../../../research/dim40-signed-octad-limits-20261225/).
The octads gain 56,320 points. The combined stars and roots gain 1,920.

For 39D discard the 953 octads containing axis 32 and renumber every
higher axis down by one. This leaves 3,812 octads of minimum distance
at least eight. Each sparse point below has squared norm eight.

## Signs, stars and roots

On each octad use all even signings of eight units. Within an octad,
two different signings differ on at least two axes. Between octads,
the checker enforces the intersection bound of four by testing that
each five-set occurs at most once.

A star seed lists a centre and four leaves in the original 40-axis
numbering. Apply `SMALL` to both lists in `seeds.json`. Use all five
block shifts in 40D. In 39D use only the listed block positions and
close the gap at axis 32 as above. Each bank consists of either sign of
two at the centre and all eight even signings of units on the leaves.
Two members of a bank have product at most four by parity or the
change of centre sign. The verifier bounds products between banks and
against octads by taking absolute values.

Include all four roots with two entries of magnitude two on each
unordered pair of axes, except centre-leaf pairs of the stars. A
retained root has product at most four with any other sparse point.
The star search maximized the number of reciprocal pairs, where each
centre is a leaf of the other. Each such pair saves four roots relative
to counting the deletions separately. There are 462 reciprocal pairs
in 39D and 560 in 40D.

## Dense points and normalization

Normalize each point to unit length. The decoding below uses bit zero
for axis zero and set bits for negative signs. Every bank takes all XOR
combinations of its generators. The verifier checks the rank and
minimum nonzero weight directly.

* In 40D each bank gives a signed row supported on 32 coordinates and 17
  independent masks that flip its signs. The minimum weight is at least
  eight, so products within a bank are at most 16. Between banks the
  checker projects both sets of generators to the common coordinates
  and tests every difference mask in the resulting affine space. The
  absolute sum of a sparse vector is at most eight, exactly half the
  product of the dense and sparse norms.
* In 39D use the 16 generators on the first 36 coordinates, with
  magnitudes six. Each bank gives its sign offset and the last three
  entries. The squared norm is 1,440. Minimum weight ten gives product
  at most 720 within each bank. Across banks the checker combines the
  minimum distance between the sign cosets with the exact product on
  the last three coordinates. The largest eight magnitudes sum to 52.
  Stars and roots have product at most 48 and 32 respectively with
  every dense point. Hence the mixed products pass since
  $4\cdot52^2\le1440\cdot8$.

## Inputs and credit

We retained the dense layers from
[Ma’s archives](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses).
The sparse search used the five-block layout and label symmetries of
the earlier 40D construction. The 39D dense layer uses the
[binary orthoplex construction](../dim39-binary-orthoplex-cosets-834460/).
See also [Ma’s source notes](https://github.com/seanmamasde/llmcosolver/blob/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses/SOURCES.md)
and [license](Ma-LICENSE.txt). The external files are unnecessary for replay.

| Input | SHA-256 |
|---|---|
| d39.npz | `dde6225f6414b758be054e611c056fae8d445c33103422fc7f53800aa48a29d8` |
| d40.npz | `d81944e757a06983d7b34e2294327a75921b468180d119de96f7527140a0ebd1` |
