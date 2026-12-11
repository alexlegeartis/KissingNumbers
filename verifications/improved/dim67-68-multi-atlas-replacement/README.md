# Atlas row replacements in 67D and 68D

| Dimension | Verified incumbent | New lower bound | Gain | Current registry |
|---|---:|---:|---:|---:|
| 67 | 454,416,648 | **454,420,744** | 4,096 | 454,699,272 |
| 68 | 486,065,946 | **486,115,098** | 49,152 | 487,243,034 |

Use zero-based indices throughout. In [67D](../dim66-68-dg-rephased-banks/)
remove the two active old fibres on atlas row 38 and the signed sparse
banks 34391 and 36283. Insert six fibres on row 38 with the common
high-degree translation 4650 and the original quadratic phases in the
original order.

In [68D](../dim68-row89-reinsertion/) keep the published row 89 and all
incumbent sparse banks. Replace the twelve active fibres on each of
rows 72 and 73 by all 24 tails on that row, in the original quadratic
phase order, with common high-degree translation 686 on each row.
Both rows have no conflict with the retained signed sparse stock.

Each fibre or sparse bank has 2,048 points. The rigorous replay uses
the published angular inequalities: only the high-degree translations
change. Dense/marked and off-axis DG gates are checked by exact
Reed–Muller coset distances. A difference of degree at least three
on a common affine 4-flat forces a sign disagreement even after
the quadratic phases. Same-plane distances, along with four-site
and pole bounds, are unchanged under the common translation.
The exact signed overlap test of the predecessor is applied to
each changed fibre, including an independent rerun of the row-89
six-bank control. Incumbent-incumbent inequalities are inherited.

Run `python3 -B verify.py` in this directory (Node.js, C++20 and BMI2).
