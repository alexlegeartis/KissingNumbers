# Extending the signed dodecacode in 94–96 dimensions

| Dimension | Earlier count | New count | Gain |
|---:|---:|---:|---:|
| 94 | 74,152,918,264 | **74,157,083,896** | +4,165,632 |
| 95 | 117,102,591,600 | **117,106,757,232** | +4,165,632 |
| 96 | 209,304,070,176 | **209,315,424,288** | +11,354,112 |

The comparison is with [the signed heads and six-row construction](../dim89-96-heads-and-rows/PROOF.md).
These are ordinary kissing lower bounds. The improvement comes from a
signed code of **1,052,672** points in a single twelve-row pattern. It
can also be used as a separate configuration in 48 dimensions.

## The inner code

Use the [previous ordering of matching frames and axes](../dim92-96-shifted-dodecacode-outer-extension/).
In each row of four coordinates a perfect matching specifies four
orthogonal axes. Their representatives have entries 2 and ±2 on one
matched pair and zero elsewhere. Choose one axis and one overall sign
per row. The total squared norm is 96. Two words of axes at Hamming
distance six or more have product at most 48. Equal axes require three
sign changes. At distance four or five, **one sign change among the
equal axes suffices**, since this lowers the bound from 64 or 56 by 16.

Write D[i] for the XOR of the cyclic shifts of 210100100101 selected
by the bits of i, starting with shift zero. Symbols use two bits each,
least significant first. D has 4,096 words and minimum distance six.
The predecessor uses exactly 256 signs per word in each full pattern.
Replace the sign code on D, preserving its size, and add axes from a
second coset as follows.

* Map the twelve bits of i to five bits with the columns in
  [guards.json](guards.json). For each image use the corresponding check
  list. A check mask requires **odd** parity of the negative signs on
  those positions. For each position in order, extend its column of
  check bits to the smallest unused nonzero four-bit integer with those
  low bits. Require zero on the additional check rows. The twelve
  distinct nonzero columns force minimum distance at least three. They
  span four bits, giving exactly 256 solutions for every syndrome.
* For every j mapping to zero, also use D[j] XOR 111 with the 32 signs
  spanned by the five listed generators. Here 111 is a decimal integer
  encoding four quaternary symbols. The new words clear the same-coset
  cap by the distance of D and of their binary sign code.
* Across the cosets only 15 differences at distance four and 48 at
  distance five require attention. For each difference i XOR j, the
  image of i is fixed since j maps to zero. On the equal-axis rows the
  two actual sets of sign projections are disjoint. The replay tests
  all 4096 × 128 pairs of axes and compares the sign projections for
  every resulting constraint. This gives 4096 × 256 + 128 × 32 points.

To search for the checks, first choose a five-generator sign space.
For each of the 63 differences list parity masks of weight at least
five on the equal axes that annihilate this space. A weight below five
would leave more than seven Hamming columns with first bit zero.
Group differences by a trial five-bit linear map. For each group choose
masks recursively, rejecting a prefix as soon as its column multiplicities
exceed the number of available extensions. An odd sum of previously
chosen checks can cover another difference at no cost. The search
changed columns of the map to reduce the number of infeasible groups
to zero. Only the resulting small certificate is needed for replay.

## Simultaneous replacement

The full [shifted lists](../dim92-96-shifted-dodecacode-outer-extension/)
survive in the predecessor, with 1,064 patterns in 94–95D and 2,970
in 96D. A pattern is encoded by two binary Golay words (a,b), as in
the shifted lists. Use only patterns with three tetrads a minus b,
b minus a, and their intersection, in that order. Within each tetrad
use increasing physical row order. Every replaced pattern retains its
original outer phase. The new local axis lists are both translated by
the old phase and by the optional common move below.

With q common rows and r matching frames, the product is at most
4(q+r). This suffices at outer distance 24−q−r at least 12. Every
closer pair differs on just one tetrad and shares eight matching rows.
On the eight shared rows we need at least two different axes. For each
choice of omitted tetrad the projected D has 16 cosets. The verifier
enumerates all 65,536 projected words and computes exact coset minima.
It reconstructs the old phase differences using the four possible
tetrads in the predecessor's binary Golay ordering.

The shift 111 belongs to the projected D on **two** of the three
eight-row sets. Rotate the twelve rows by zero, four or eight positions,
including their signs, before applying the outer phase. The code D is
cyclic. This moves the one affected projection to a convenient place.
Process eligible patterns in file order. Try rotations changing the
fewest neighbor projections first, breaking ties by rotation index.
At index 76 (zero-based) of the shortened list both axis lists also
use the common XOR translation 87. The final replay checks all old and
new coset combinations on all 143 or 518 close pairs. It also checks
the literal later monochromatic and mixed pattern lists. Patterns with
any potentially active later interface keep their original axes and
signs. In all, 1,017 and 2,772 full patterns are replaced.

## Interfaces and replay

For 94–95D all changed points vanish on the head. Each occupied row
sees at most 4 against a dense row or a six-row flat or triality point.
This gives 48 at squared norm 96 and 24 at squared norm 24. The six-site
layer sees at most 12 × 2, the Reed–Solomon layer at most 6 × 4 × 2,
and roots at most 4√48. For the 85 short matching patterns of weight
w the squared norm is 4w and the raw cap is 2√2(q+r), so the verifier
requires (q+r)² ≤ 12w. All these estimates are independent of signs.
The unchanged part of the preceding construction is an inherited premise.

Run with Python 3.10+ and the standard library from this directory.
The eight pinned parent inputs in [inputs.sha256](inputs.sha256) must
be available in the sibling directories.

```sh
python3 -B test_verify.py
python3 -B verify.py
```
