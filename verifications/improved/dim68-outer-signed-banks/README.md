# 68D outer supports and pointwise sparse refill

**Verified lower bound 487,243,034**, an increase of **28,160** from
[487,214,874](../dim67-68-expanded-hyperplane-palette/). Keep the
whole expanded hyperplane palette. Add six complete sparse banks
on new zero-tail supports (12,288 points), and restore 15,872
individual signings on nine previously deleted supports.

## Complete banks

The search enumerated 1,092,701 previously unused weight-16 supports
in the doubly even part of the dual of the 64-coordinate dense
carrier. The certificate uses only the six literal selected masks.
Each is orthogonal modulo two to every dense generator and meets
every retained sparse support and every other new support on at
most eight sites. Thus the original dense, sparse and weighted
donor angles survive. In particular, if a new sparse support hits
a weighted donor's large reversed mark, even parity forces a
sign disagreement.

Against the atlas, an overlap of at most 12 body sites is safe.
At overlap 14 a sign disagreement suffices. At overlap 16 it must
be accompanied by even total disagreement. The checker verifies
these conditions from the signed rows in the witness and the
literal phases of every surviving atlas fibre. Each balanced
dual then completes to a full affine extended-Hamming bank of
2,048 words and minimum distance four.

## Pointwise refill

A whole bank may collide with the atlas even when most of its
signings remain legal. On each paid support retain the old total
parity and every old sparse–sparse guard, and keep only signings
that pass every atlas angle. For each atlas overlap the checker
reduces the possible relative sign errors modulo the projected
atlas kernel. It excludes a zero-error word, and when necessary
all possible one-unit-error words, with exact binary arithmetic.
The retained signings come from a single affine extended-Hamming
bank per support, so their mutual angle is inherited. A magnitude
check covers their interface with the six complete new banks.

Run `python3 -B verify.py` here with a BMI2 x86-64 CPU and C++20
compiler. It pins the [current atlas](../dim67-68-expanded-hyperplane-palette/),
replays the original controls and independently checks the extra
points. No optimizer or floating-point angle tests are used.
