# 67D: restore six complete sparse sign banks by changing their check charts

**Verified lower bound: 454,699,272**, a net increase of **1,280** over
[454,697,992](../dim67-pointwise-sparse-refill/). We replace 5,376 old
points by 6,656 new ones. The underlying supports, the entire expanded
atlas, two already complete restored sign banks, and all other stock
are unchanged. The new set need not contain the old set.

The first pointwise refill worked within one translated extended
Hamming chart per support. Six supports still missed some points.
Here the homogeneous parity-check rows change on those six supports,
not just their phase. Keep total parity and every old sparse-pair
guard, and complete the balanced checks to rank five with all 16
columns distinct. Each of the six new affine charts gives an entire
distance-four, 2,048-point bank, with no residual deletion against the
actual 67D atlas. Two other banks retain their previous translations.

The search counted atlas-safe chart words through an exact binary
Walsh transform. This is not needed for the proof. The literal check
masks and phases are in `rechart.inc`. The independent replay
enumerates the 2,048 words of each chart, all atlas-kernel words for
dangerous overlaps, and every relevant inter-bank sparse guard and
refill-refill projected sign pair. The unchanged total parity and
support shape preserve the previous dense, weighted-donor, and small
support gates. The replay also counts the intersection of each old
chart's retained population with its replacement, giving the gross
additions and removals quoted above.

Run from the repository root (Python 3, C++20 and BMI2-capable x86-64):

    python3 -B verifications/improved/dim67-balanced-chart-restoration/verify.py

The prior pointwise result and expanded 67D atlas are pinned. This is
a lower bound, not an exact kissing number or a worldwide priority
claim.
