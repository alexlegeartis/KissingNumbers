# Larger exchanges above 31D, 5 December 2026

The verified continuation is **487,243,034 in 68D**, up **28,160**
from 487,214,874. Six new outer supports give twelve thousand
points. Reopening nine previously paid sparse banks pointwise
gives the rest. The other attempted changes below do not establish
a higher bound. [Exact continuation](../../verifications/improved/dim68-outer-signed-banks/)

## 68D carrier search

`cubic_dist.cpp` uses the cycle and transvection to reproduce the six
linear-substitution orbits of cubic forms, then checks each
representative against all degree-at-most-two sign phases. The
resulting distance table is an input to the three finite searches.
The test for an anchor label pair is an exact minimum Hamming
distance of at least 16, sufficient for the two complete RM(2,6)
cosets to coexist as uniform dense directions.

`carrier_drops.cpp` retains entire blocks of the incumbent's
rank-four translation period. Exactly 16 options survive against
each union of four complete blocks, and exactly 48 against each
union of three. Maximum cliques in those residual graphs recover
but do not improve the 80 old labels. This also covers arbitrary
partial retention of the dropped blocks in this particular
complete-block neighborhood.

`carrier_mixed.cpp` allows roughly 13–38 individual labels to leave
and searches their replacement graph. The 15,000 neighborhoods
did not find an 81st label. The cheapest external labels have five
blockers (64 labels), with 320 labels at cost six and 576 at cost
seven. `carrier.cpp` searches different rank-three and rank-four
translation periods in the ambient cubic quotient as well as near
the incumbent period. Those period searches were scoped and did
not produce a larger carrier.

An 84-label carrier would be sufficient for the million-scale
goal even without the old weighted donors or hyperplane atlas.
The signed weight-16 and four-site stock can be carried into
such a uniform dense construction by magnitude bounds. The
checks above do not bound more general carriers.

## Lower shelves

- **36D.** Each of the three two-block norm-6 by norm-6 positions
  has 4,032 choices per block. Direct integer bitsets checked all
  16,257,024 pairs in each position against the frozen norm-4 by
  norm-8 stock and the axial minimum vectors. Exactly the 72,576
  known pairs survive in each position. The joint charge scan
  found zero additional pairs with at most two blockers among
  the two-block norm-4 by norm-8 and norm-6 by norm-6 stock. The
  triple-root stock is automatically compatible by the
  Coxeter–Todd minimum. These results do not close larger
  simultaneous trades or nonlattice bodies.
- **38D.** `coset_move.cpp` exhausts all 630 single body
  transpositions and all affine translations using the 15-dimensional
  common kernel. Every trial has a perfect bipartite matching
  across the exclusive banks, so this union move cannot increase
  the count. Forty rank-14 subcodes, with multiple head radii
  and directions, did not give a new witness in the tested
  price-four neighborhoods. Some of those searches timed out
  without an optimality certificate. The independent octad
  ejection walk over all supports costing at most six existing
  supports also found no new witness.

## Rejected amplification

Folding onto one side of a plane reduces cross-products between
reflected and unreflected copies of **different** retained source
points. It does not bound the pair formed by a point and its
own reflection. That pair requires the squared projection onto
the normal to be at least one quarter of the squared vector norm.
The dense donors in the 68D tail plane fail this test by a wide
margin. Counting both copies would spuriously add about 2.75
million. The same issue invalidates the apparent multichamber
amplifications tried in the lower dimensions.

`four_tail_supports.txt` and `four_tail_probe.inc` record a
separate failed 68D probe. The 480 masks were screened against
the retained sparse supports and then the literal atlas on
individual signings. None survived that treated interface.
