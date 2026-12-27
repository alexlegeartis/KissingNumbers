# Two projective lines give 1,351,600 kissing points in 40D

Seven orbits on two copies of the projective line over the field of
19 elements give **5,415 octads**. Shortening this one code gives two more
lower bounds, **950,676 in 39D** and **710,012 in 38D**.

| Dimension | Dense points | Signed octads | Roots | Total | Previous | Gain |
|---:|---:|---:|---:|---:|---:|---:|
| 38 | 262,144 | 3,477 × 128 | 2,812 | **710,012** | 695,800 | 14,212 |
| 39 | 393,216 | 4,332 × 128 | 2,964 | **950,676** | 885,964 | 64,712 |
| 40 | 655,360 | 5,415 × 128 | 3,120 | **1,351,600** | 1,270,640 | 80,960 |

Run `python verify.py` for all three bounds. Run `python check_search.py`
for the separate maximum over unions of orbits in 40D. Both scripts use
Python 3.10+ and the standard library. The point counts are in
[claims.json](claims.json). Neither proof needs a solver or network access.

## The common octad code

Each line has labels $0,1,\ldots,18,\infty$. Store infinity at position
19 and add 20 to the positions on the second line. Act on both lines
by the same transformation, using the generators $x\mapsto x+1$ and
$x\mapsto -1/x$. The first fixes infinity and the second swaps zero
and infinity. The resulting group has 3,420 elements.

| First line | Second line | Orbit size |
|---|---|---:|
| 11, 15, 16, 17 | 0, 1, 2, 6 | 285 |
| 8, 9, 10, 14 | 0, 4, 5, 6 | 285 |
| 1, 7, 12, 17 | 0, 2, 3, 6 | 855 |
| 16, 18 | 0, 1, 4, 5, 6, 7 | 570 |
| 2, 4, 5, 11, 13, 14 | 0, 1 | 570 |
| 0, 9, 10, 12 | 0, 1, 2, 6 | 1,140 |
| 2, 3, 10, 15 | 0, 1, 2, 3 | 1,710 |

The orbits are disjoint. Each infinity lies in 1,083 octads and both
lie together in 228. Discard every octad containing the second infinity
for 39D, then also discard every octad containing the first for 38D.
Close the gaps in the coordinate numbering. This gives
$5415-1083=4332$ and $5415-2\cdot1083+228=3477$.

The [optional search replay](check_search.py) takes one representative
of each first-line subset orbit. It enumerates second-line choices
under that representative's stabilizer. The resulting orbit sizes sum to
$\binom{40}{8}$. Exactly 41 orbits satisfy the intersection bound internally.
To test compatibility of two orbits, fix one member of the first and
compare with every member of the second. An exhaustive weighted clique
search gives a maximum of 5,415 octads under this specified group action.
The unrestricted constant-weight code problem and the kissing numbers
remain open.

## Geometric verification

Normalize each point separately to unit length. On each octad take
the 128 signings of eight units with even negative parity. On each
unordered pair of coordinates take all four roots with entries of
magnitude two. The squared norm is eight. Within one octad at least
two signs differ. Across octads a repeated five-subset would be
necessary to have product above four. In 40D the verifier checks all
303,240 five-subsets. Two distinct roots have product at most four,
as does a root paired with an octad.

The dense rows are specified by [dense.json](dense.json). In a binary
mask, bit zero is the first coordinate and a set bit flips its sign.
Enumerate every XOR combination of the indicated generators.

* **38D.** Four cosets of a binary [36,16,10] code carry 36 signs of
  unit magnitude and the two final signs scaled by $\sqrt{2}$. The
  squared norm is 40. Two banks at adjacent square vertices have
  minimum binary distance eight. Opposite vertices give distance six.
  The sum of the eight largest magnitudes is $6+2\sqrt{2}\le\sqrt{80}$.
* **39D.** Six cosets of the same code carry magnitudes six on 36 axes.
  The last three entries have magnitudes 4, 8 and 8 in some order.
  The squared norm is 1,440. The eight largest magnitudes sum to 52.
* **40D.** Five banks of 32 signed units each have 17 independent
  sign generators and minimum distance eight within the bank. For
  two banks the verifier projects their generators to the shared
  coordinates and enumerates every possible sign difference.

The verifier uses the minimum distance for each pair of cosets and the
exact inner product of their tails. It checks all mixed products using
the magnitude bounds above and the four-unit absolute sum of a root.

## Sources and comparisons

The dense layers come from the [38D square lift](../dim38-binary-square-cosets-660280/),
the [39D orthoplex lift](../dim39-binary-orthoplex-cosets-834460/) and
[the preceding five-block package](../dim39-40-five-block-orbits/).
The latter supplies the 39D and 40D rows and the common binary generators
from [Grassl's Sh1 code](https://www.codetables.de/BKLC/BKLC.php?q=2&n=36&k=16).
See its [Ma license](../dim39-40-five-block-orbits/Ma-LICENSE.txt).
The earlier [38D record](../dim34-38-signed-support-extensions/) used
a larger dense layer. In 38D the new sparse points add 79,748 while
the dense layer loses 65,536. In 39D and 40D the entire gain comes
from the sparse construction.

The [26 December 2026 snapshot at 21:21 UTC](../../../upper_bounds/cohn_20261226_2121.json)
lists the three previous counts used above. Relative to the
[earlier snapshot](../../../upper_bounds/cohn_20261226.json), the gains
are 24,368, 109,696 and 139,200 points respectively.
