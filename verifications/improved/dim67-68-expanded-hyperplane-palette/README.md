# Expanded hyperplane palettes with sparse sign recovery

| Dimension | Verified predecessor | New verified lower bound | Net gain | Gain over predecessor |
|---|---:|---:|---:|---:|
| 67 | 454,420,744 | **454,682,888** | 262,144 | 0.05769% |
| 68 | 486,115,098 | **487,214,874** | 1,099,776 | 0.22624% |

The [predecessor](../dim67-68-multi-atlas-replacement/) uses only 46 of
the 126 affine hyperplanes in the 64-coordinate truth-table body. We
open the other hyperplanes, and allow each tail to accept different
partners when checking cross-plane conflicts. On distinct intersecting
hyperplanes two different 24-cell tails are automatically compatible.
Equal tails need a single sign disagreement on their 16 common body
coordinates. A parity difference on the intersection or one of its
coordinate halves certifies it for a whole quadratic sign bank. This
lets the search allocate the atlas entries unevenly rather than
accepting or rejecting a row with every tail at once. The result uses 69
active hyperplanes in each dimension, up from 44 in 67D and 46 in 68D.

Each atlas fibre and each signed sparse bank contains 2,048 points.

| Dimension | Atlas fibres added | Old atlas fibres removed | Signed sparse banks rephased and kept | Additional signed sparse banks removed |
|---|---:|---:|---:|---:|
| 67 | 182 | 48 | 50 | 6 |
| 68 | 612 | 50 | 96 | 25 |

The sparse banks that would have collided with the new atlas are not
automatically lost. Translate their binary sign codes on the same
coordinate support. A translation preserves the total parity and each
shared sparse–sparse guard separately, so it preserves the inherited
dense and weighted donor constraints as well as all sparse–sparse
angles. The original affine 2-flat, four-site and pole bounds are
magnitude bounds. Recheck all remaining sparse–atlas pairs after the
translations. In 68D this recovers 96 of the 121 otherwise deleted
banks, worth 196,608 points.

`witness67.txt` and `witness68.txt` are literal changes to the previously
verified stock, in zero-based indexing. The header records the numbers
of added fibres, removed fibres, deleted sparse banks, and rephased
sparse banks. A fibre row is `hyperplane high-phase tail quadratic-phase
kernel-flag`. The two sparse lists contain bank IDs, then bank-ID/mask
pairs. The kernel flag is 0 for every selected fibre. The checker also
understands the nested half-bank used in the search, but neither result
depends on it. The two `verification*.json` files record the replayed
counts.

`check.inc` rebuilds all changed angular tests using integers. It
checks the full dense and off-axis donor cosets, including every
weight-four representative for the marked triple condition. For
sparse overlap it builds a basis of the projected relative sign
space and tests all possible zero- and one-sign errors at the exact
threshold. This differs from the search's dual-constraint test.
It reconstructs the incumbent atlas and reproduces its exact old
bank deletions as a control. Unchanged layers and their mutual angles
are inherited from the pinned certificates.

Run `python3 -B verify.py` from this directory. The checker requires
a BMI2-capable x86-64 CPU and a C++20 compiler, and checks both
dimensions by default. Pass `67` or `68` to check one. No optimizer,
NumPy or Node.js is needed for the replay.
