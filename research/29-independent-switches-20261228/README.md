# At least $2^{321}$ pairwise noncongruent configurations of 232,932 points in 29D

The cardinality stays at the [Takhanov v7 bound](https://github.com/k-nic/KissingNumbers/blob/c532a4d478076fa2c3eabc0fdc120cc8911d8343/version7/certificates/dim29/r29_232932.npz).
The two endpoint configurations have 230,488 common rows. Their remaining
2,444 rows on each side permit **347 independent binary choices**. We
restrict some choices to distinguish the resulting configurations under
all orthogonal transformations, including reflections.

## Generate a member

Run with Python 3.10+ and NumPy. Any integer $0\le i<2^{321}$ selects a
member of the noncongruent family. The default is zero.

```sh
python verify.py --index 0 --export points29.bin
```

Read consecutive rows of 29 signed one-byte integers with no header.
The squared norm is 128, and the largest scalar product of distinct
rows is 64. Divide the coordinates by $\sqrt{128}$ for unit vectors.
The default member has 395,125,176 contacts and 116,320 opposite pairs.

## Independent exchanges

The search used the same octad and complement as the
[30D construction](../../verifications/improved/dim30-antipodal-exchange/).
We varied the midpoint assignments, both tail layers and the octad
products. From 112 runs reaching the starting cardinality we extracted
balanced connected components of the conflict graphs with the original
input. We selected mutually compatible exchanges closed under negation.
The certificate is independent of the search.

In `design29.npz`, the common rows use sign masks on the octad, its
complement in the first 24 coordinates and the five trailing coordinates.
The arrays `old` and `new` list the two endpoints of each exchange in
consecutive blocks of the lengths in `sizes`. Let those blocks be
$X_i,Y_i$. The verifier checks the digest of the original sorted
coordinates and both complete endpoint configurations. For the original
it uses antipodality to reduce the number of scalar products. All partial
sums are integers of magnitude at most 128, exactly represented in binary32.

Join $x\in X_i$ to $y\in Y_j$ if $x\cdot y>64$. Every edge has $i=j$.
Thus we may choose either side of each of the 347 blocks independently.
The two sides have equal size, and the total is always 232,932. Distinct
choices give distinct coordinate sets because all the stored rows are
different.

## Distinguishing configurations geometrically

Negation induces an involution $i\mapsto h$ on the blocks, sending
$X_i$ to $X_h$ and $Y_i$ to $Y_h$. It has one fixed block and 173 pairs.
The common set is antipodal. Choosing the same side in a pair preserves
antipodality. Choosing opposite sides leaves exactly the rows
$X_i\cup Y_h$ or their negatives unpaired.

On the set of unpaired rows, join two rows for scalar product below
$-64$. A mixed pair gives a single connected component, since negating
the second side recovers precisely the conflict graph of that exchange.
There are no edges between different pairs. Both the unpaired rows and
the connected components are intrinsic to the configuration.

Mark every component of size 24, 32 or 64, and every component of size
four whose minimum scalar product is $-112$. Exactly 14 block pairs can
produce these types. We fix 12 of these pairs to the mixed choices in
`ANCHORS` and require equal choices for the other two. Thus the marked
set is always the same 292 rows. These restrictions leave
$347-2\cdot12-2=321$ independent bits.

Finally, color the marked rows alike. At each step give each row a new
color determined by its previous color and the multiset of pairs
(neighbor color, scalar product) over all marked rows. Every isometry
between two members preserves these colors. The check obtains 292
different colors and certifies rank 29 by elimination modulo 101. Any
such isometry fixes every marked row and therefore fixes the whole
ambient space. Distinct indices consequently give noncongruent codes.
