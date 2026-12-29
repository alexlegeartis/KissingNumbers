# A 32-dimensional kissing configuration with 431,848 points

This antipodal code improves [Y. Yu’s LoopOPT count of 431,840](https://github.com/YUYING07/LoopOPT/blob/main/assets/kissing-numbers/comparison.md) by **eight points**. The four-root layer gains one product of 16 points. On one heavy line we keep two edges of a triangle and give up the eight points on its third edge.

## Replay

Run the following commands in this directory with Python 3.10+ and NumPy. The first command alone proves the lower bound. The remaining commands check the exchange with our earlier code and give an independent all-pairs check using a C++17 compiler. Use a fresh directory for the signed-byte export.

```sh
python verify.py
python verify.py --compare --export points
c++ -O3 -march=native -std=c++17 -fopenmp ../dim31-35-e8-exchanges/check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs 32 431848 points/d32.bin
```

[The verifier](verify.py) reconstructs the configuration from [531 words](extra.txt), checks every pair of products and compares the resulting coordinate digest with [the ledger](claims.json). Each product is a Cartesian product in four orthogonal blocks. The minimum squared distance across two products is the sum of the four local minima. Within each product, distinct points differ in at least one block, where the minimum squared distance is at least 32. The verifier checks these inequalities and all squared norms with integer arithmetic.

[The independent checker](../dim31-35-e8-exchanges/check_pairs.cpp) reads the 431,848 rows of 32 signed bytes without a header. All squared norms equal 32. Among **93,246,131,628** unordered pairs the maximum dot product is 16. Exactly 704,308,456 pairs attain this value and 215,924 pairs are antipodal. Dividing by $\sqrt{32}$ gives unit vectors with angular separation at least 60°. See [the recorded checks](verification.txt).

## Construction

Use the [four E8 blocks](../dim32-34-four-e8-blocks/), the [frame from two alternating forms](../dim32-e8-alternating-forms/) and the [split triangle rule](../dim32-e8-split-triangles/). Each byte of a word selects an eight-dimensional factor. Zero denotes the origin. A root label gives a pair of opposite vectors of squared norm 8. A heavy label gives eight antipodal pairs of squared norm 16. A heavy line means one such pair. The signs in different factors vary independently.

| Layer | Count | Points |
| --- | ---: | ---: |
| Axial points | 4 × 240 | 960 |
| Two heavy factors | 90 × 256 | 23,040 |
| A heavy factor and two equal root labels | 480 × 64 | 30,720 |
| Triangles with distinct root labels | 1,680 × 8 × 3 × 8 − 8 | 322,552 |
| Four-root frame | 2,880 × 16 | 46,080 |
| Extra four-root products | 531 × 16 | 8,496 |
| **Total** | | **431,848** |

For each of 1,680 comparisons the two orders of the root labels define two directed triangles on the three positions outside the heavy block. On each heavy line choose one order. Each directed edge places one root at its source, the other at its target and zero at the remaining position. This gives eight sign choices per edge. There are 265 comparisons using both orders on different lines.

Exactly one line loses both complete orientations. The heavy label is `de` in the second block and the root labels are `2e` and `fe`. Number the heavy lines from zero in the order of the representatives $v<-v$ in the block alphabet. The masks of forbidden lines in the two orders are `3d` and `d2` in hexadecimal. They overlap in bit 4, with representative $(-1,1,-1,1,-1,-1,1,-3)$.

* On this line, `2ebbfe8e` rules out the first orientation and `bcacfe2e` rules out the second.
* Use the first orientation on mask `c2` and the second on `3d`. Test the three edges separately. Only `00defe2e` needs a smaller mask, `2d`. The two edges `fede2e00` and `2ede00fe` retain all of `3d`.

## Finding the exchange

We started from the [graph of 15,120 candidate words](../dim32-e8-split-triangles/pool.py). Its edges combine two restrictions. Some pairs violate the dot product limit directly. Others request opposite orientations on the same heavy line. We kept the first restriction and allowed selected violations of the second, charging half a word for a lost edge. The final check reconstructs the actual loss from the coordinates.

To change many words at once, we picked 192 disjoint four-cycles and selected one vertex per cycle. We encoded each choice by two bits relative to an initial selection. Equalities between bits on interacting cycles left 96 binary variables. We held 48 fixed and searched the remaining choices jointly with the other words, scoring the two possible sides of each of another 96 four-cycles as the selection changed. The certificate uses only the resulting list.

The [previous 431,840-point code](../dim31-35-e8-exchanges/) and this one share 376 extra words. Replacing 154 by 155 and rebuilding the triangles removes **26,832 points** and inserts **26,840**. The exchange omits 5,432 of the 99,020 points required by the [conditional integer completion bound](../../../research/dim32-integer-completion-20261229/). The optional `--compare` check reconstructs the fixed set and counts these changes directly.
