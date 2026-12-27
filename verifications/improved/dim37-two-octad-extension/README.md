# 601,356 kissing points in 37 dimensions

Replace 57 full octads by 59 and choose the stars again. This adds
**248 points** to the [601,108-point construction](../dim34-38-signed-support-extensions/).
The dense rows and nine families of 64 exceptional signings stay fixed.

| Family | Previous | New |
|---|---:|---:|
| Dense | 262,144 | 262,144 |
| Full signed octads | 2,622 × 128 | 2,624 × 128 |
| Other octad points | 576 | 576 |
| Stars | 34 × 16 | 33 × 16 |
| Roots | 557 × 4 | 559 × 4 |
| Total | 601,108 | **601,356** |

The search indexed every five-subset of the current octads. Inserting a
candidate with two conflicts can reduce the count by one. We allowed this
loss for a sequence of exchanges and restored the starting point if the
sequence failed to recover the count. Repeating the search from an improved
packing exposed new choices. An integer program selected octads and stars
together from the alternatives encountered during these walks.

Each star excludes four sets of four roots through its centre and leaves.
If two stars use the same pair in opposite directions, we exclude that set
of roots only once. There were 27 reciprocal pairs and there are now 25.
The net change is 128 × (59 − 57) + 4 × (25 − 27) = 248.

Run `python verify.py` from this directory in a checkout with Python 3.10+
and the standard library. The [exchange file](exchange.json) gives the
removed and inserted masks and the new stars, using zero-based axes and
bit zero for the first coordinate. The replay verifies both configurations
with the [parent geometric checks](../dim34-38-signed-support-extensions/verify.py).
The parent package documents the sources and the sign conventions.
The construction gives a lower bound. Optimality is open.
