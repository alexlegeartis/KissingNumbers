# Partial triangles on four E8 blocks

Allowing one edge to be absent on a heavy antipodal pair improves the [December 29 update of Y. Yu’s LoopOPT constructions](https://github.com/YUYING07/LoopOPT/blob/8ef4d20c1408b97438bc57200bfe24f7c7425047/assets/kissing-numbers/comparison.md) in all three dimensions. These are constructive lower bounds.

| Dimension | Earlier here | Updated LoopOPT | Here | Gain over Yu | Pairs checked | Pairs at 60° |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 33 | 442,386 | 442,530 | **442,594** | +64 | 97,944,503,121 | 712,241,368 |
| 34 | 456,470 | 456,534 | **456,590** | +56 | 104,236,985,755 | 722,326,198 |
| 35 | 482,028 | 482,140 | **482,228** | +88 | 116,271,680,878 | 743,327,504 |

## Verification

Run the first command in this directory with Python 3.10+ and NumPy. [verify.py](verify.py) reconstructs the three codes from [d33.txt](d33.txt), [d34.txt](d34.txt) and [d35.txt](d35.txt). It checks every local lift, norm and product distance against the [ledger](claims.json). Verification needs no network, solver or search history.

```sh
python verify.py
python verify.py --export points
c++ -O3 -std=c++17 -march=native -fopenmp ../dim31-35-e8-exchanges/check_pairs.cpp -o check_pairs
export OMP_NUM_THREADS=8
./check_pairs 33 442594 points/d33.bin
./check_pairs 34 456590 points/d34.bin
./check_pairs 35 482228 points/d35.bin
```

The optional export checks SHA-256 and writes into a new directory. Each row has one signed byte per dimension, with no header. The [coordinate checker](../dim31-35-e8-exchanges/check_pairs.cpp) checks all **318,453,169,754** unordered pairs within the three codes and counts antipodes. The maximum scalar product is 16 in each code. The CPU and GPU checks agree on every contact count in the table.

## The exchange

The [32D code with a trimmed triangle](../dim32-e8-trimmed-triangle/) uses the same eight-point trade on one heavy line. In 33–35D we make several such trades jointly with the choices of tail products. Use the [previous four-block construction](../dim31-35-e8-exchanges/) with the same axial and two-heavy products, equal-root triangles and [2,880 four-root frame words](../dim32-e8-alternating-forms/). Each line of a certificate gives four hexadecimal bytes. The first group lists extra four-root words. A blank line separates each subsequent group of three-root words on one tail line. Take all signs independently and both signs of each tail. Each listed word contributes 16 points.

In the [split triangle rule](../dim32-e8-split-triangles/) the heavy label has eight antipodal pairs. Fix one of them. Write the other three positions in increasing cyclic order. Each of the two orders of the distinct root labels gives three directed edges. On one edge put the two roots in that order, with zero in the unused position. This contributes $2\cdot2\cdot2=8$ points from the signs of the heavy lift and the two roots.

Check each edge against all the listed words and the frame. The heavy lift is fixed up to sign. Add the absolute inner products in the four positions. The edge survives when every sum is at most 16. Use a complete triangle whenever possible, preferring the first order on ties. As in the preceding construction, use a common order on all eight pairs if one works everywhere.

**When both orders lose an edge, retain two compatible edges.** Usually the order with more surviving edges provides both, with ties going to the first order. In three cases in 35D only the same single edge survives in the two orders. Use both orders on that edge. The two roots are orthogonal, so the scalar product between these products is at most 16 from the heavy position. In every case the cost relative to a complete triangle is eight points.

| Dimension | Extra four-root words | Three-root words by tail line | Missing edges | Of these, pairs using both orders on one edge |
| ---: | ---: | --- | ---: | ---: |
| 33 | 501 | 712 | 22 | 0 |
| 34 | 467 | 638, 327, 653 | 17 | 0 |
| 35 | 422 | 672, 672, 640, 642, 318, 297 | 17 | 3 |

Let $q,t$ count the extra four-root and three-root words, $m$ the tail lines and $e$ the missing edges. The updated count is

$$423360+16(q+t)-8e+2m+384\,\mathbf{1}_{d=35}.$$

For example, the 33D exchange adds a net 15 words and sacrifices 22 edges. The gain is $15\cdot16-22\cdot8=64$.

## Coordinates and exact distances

Use the [E8 lift sets](../dim32-34-four-e8-blocks/) and the [tail lines](../dim33-35-e8-packets/#the-new-layers) in the order below. Each line also contributes two poles with zero body and twice the signed tail.

* In 33D use $(1)$ with squared length 8.
* In 34D use $(1,0),(0,1),(1,-1)$ with Gram matrix $\left(\begin{smallmatrix}8&4\\4&8\end{smallmatrix}\right)$.
* In 35D use $(2,2,0),(-2,2,0),(2,0,2),(-2,0,2),(0,2,2),(0,-2,2)$ in orthonormal coordinates. Also take the heavy label 16 in any one block with zeros elsewhere and tail $\pm4$ along any of the three coordinate axes. This gives the additional 384 points.

For Euclidean unit vectors multiply the last coordinate in 33D by $\sqrt8$, or replace the last pair $(a,b)$ in 34D by $(\sqrt8 a+\sqrt2 b,\sqrt6 b)$. Then divide the full row in every dimension by $\sqrt{32}$.

The geometric check uses integer arithmetic. Within a Cartesian product two distinct points differ in at least one factor by squared distance at least 32. Between products the exact minimum is the sum of the four factor minima and the squared distance between the tails. The verifier checks this for every product pair, including the restricted sets of heavy lifts. With squared norm 32 this gives a minimum angle of 60 degrees.

## Search and reference data

We started from the updated LoopOPT certificates. In a neighborhood of the current selection we excluded pairs of root words whose maximum body product plus absolute tail product exceeded 16. For each heavy antipodal pair we recorded which words would forbid each of the two full orientations. A Boolean penalty applies once if both orientations are forbidden, regardless of the number of conflicting words. We used CP-SAT to maximize twice the number of chosen words minus the sum of these penalties, fixing different subsets between runs. This score assumes that two edges survive on every penalized pair. The verifier checks that assumption separately and reconstructs the actual coordinates.

The [reference ZIP](https://github.com/YUYING07/LoopOPT/blob/8ef4d20c1408b97438bc57200bfe24f7c7425047/assets/kissing-numbers/loopopt-kissing-d02-d35.zip) has SHA-256 `e2c0ebc4989c16db03d3288573480ce4d1836020621375ff7d08f097dc228a08`. The optional command `python verify.py --compare loopopt-kissing-d02-d35.zip` reads the lists in its `certificates` directory and reproduces the exchange counts below. The common frame is included on both sides.

| Dimension | Four roots removed / added | Three roots removed / added by line |
| ---: | ---: | --- |
| 33 | 28 / 35 | 38 / 46 |
| 34 | 45 / 58 | 107 / 107, 58 / 54, 157 / 160 |
| 35 | 29 / 37 | 94 / 96, 100 / 101, 86 / 84, 95 / 96, 13 / 16, 15 / 16 |
