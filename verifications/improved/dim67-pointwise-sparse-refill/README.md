# 67D pointwise refill of eight sparse banks

**Verified lower bound: 454,697,992**, an increase of **15,104** over the
[previous 67D construction of 454,682,888](../dim67-68-expanded-hyperplane-palette/).
No incumbent point or atlas fibre is removed. This is a lower bound, not a
claim of the exact kissing number.

Two sparse supports in the older atlas and six in the expanded atlas were
entirely deleted when some signs failed the angular tests. Adapt the [68D
pointwise refill](../dim68-outer-signed-banks/) to the actual 67D atlas and
restore only the signs which pass. Each support gets one affine translate of
its old completed extended-Hamming chart; the translate preserves the total
parity and every shared sparse-pair parity guard. Thus it preserves the
incumbent dense and weighted-donor tests, which use total parity and support
shape, and every sparse-sparse test. The shape tests for four-site points
and poles are unchanged. On a support, the original code has distance four,
so any subset of the translated chart is legal.

The literal zero-based support indices, retained counts and 16-bit chart
translations are in `refill.inc`. The full replay enumerates each translated
chart and the explicitly listed atlas kernels. Sparse-atlas dot products
are measured in units of sqrt(2); norms squared are 16 and 72, so the limit
is 12 in those units. An aligned overlap of total weight above 12 can only
violate after zero mismatches or, if the weight is above 14, one mismatch
of magnitude one. The checker enumerates all these forbidden projected
patterns for every surviving atlas fibre. It independently rechecks the
magnitude/guard inventory for every refill versus every incumbent sparse
support, and exact projected signs for all eight refill pairs where the
raw support intersection exceeds eight. The eight counts are
1920, 1792, 1792, 1920, 2048, 1792, 1792 and 2048.

Run from the repository root (Python 3, C++20, BMI2-capable x86-64):

    python3 -B verifications/improved/dim67-pointwise-sparse-refill/verify.py

The previous atlas certificate, its literal 67D witness and predecessor
reconstruction are hash-pinned. The base construction and earlier 68D
method remain separately credited in their original packages.
