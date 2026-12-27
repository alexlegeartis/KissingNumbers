# 456,472 kissing points in 35 dimensions

The [previous 35D construction](../dim34-38-signed-support-extensions/) has
456,468 points. Replace 58 of its 2,138 octads and reselect the stars.
The gain of **4 points** comes from increasing the number of reciprocal
centre-leaf pairs from 50 to 51.

| Family | Previous | Here |
|---|---:|---:|
| Dense | 180,224 | 180,224 |
| Even signings of octads | 273,664 | 273,664 |
| Stars | 49 × 16 | 50 × 16 |
| Roots | 449 × 4 | 446 × 4 |
| Total | **456,468** | **456,472** |

## Counting the gain

A star uses four directed incidences from its centre to its leaves. Each
directed incidence excludes the four signed roots on the underlying pair
of axes. If both directions occur, count the exclusion only once. The
50 stars thus exclude 200 − 51 = 149 pairs. Of the 595 unordered
pairs in 35D, 446 retain all four roots. Each star contributes 16 points,
so the net contribution of stars and roots is $4(595+51)$.

## Search and replay

We walked among equally large packings and occasionally retained a
packing with one fewer octad for a sequence of replacements. We recorded
alternatives only after the count recovered. The search grouped mutually
incompatible alternatives, then chose full octads and stars together
to maximize the number of reciprocal pairs. The certificate establishes
a lower bound. Optimality is open.

Run `python verify.py` from this directory in a checkout with Python 3.10+
and the standard library. The [exchange file](exchange.json) lists the
removed and inserted support masks, with bit zero for axis zero. Each
star gives the centre followed by its four leaves. The script rechecks
both configurations using the [shared geometric proof](../dim34-38-signed-support-extensions/verify.py).
That package also documents the dense signs, sources and licenses.
