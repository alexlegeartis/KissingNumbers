# Joint exchanges on four E8 blocks in 33–35 dimensions

The largest gain is in **35D**. Replacing 33,224 points with 33,496 raises the lower bound by **272** to **486,836**. The table compares all three constructions with the [preceding certificates](../dim33-35-e8-flexible-triangles/) and [Y. Yu’s December 29 LoopOPT table](https://github.com/YUYING07/LoopOPT/blob/2b988c1d7127a49767b2a64466d7b45f3e04d2b1/assets/kissing-numbers/comparison.md).

| Dimension | Previous here | LoopOPT | Here | Gain here | Gain over Yu |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 33 | 442,754 | 442,530 | **442,810** | +56 | +280 |
| 34 | 457,038 | 456,534 | **457,070** | +32 | +536 |
| 35 | 486,564 | 482,204 | **486,836** | +272 | +4,632 |

## Reproduce the bounds

Run the following commands in this directory. Python 3.10+ and NumPy suffice for the proof. The first command checks all three configurations using integer distances. The second compares their coordinates with the previous constructions. The remaining commands export signed bytes into a fresh directory and independently check all **321,000,792,590** unordered pairs within the three files. The C++17 checker can also run without OpenMP.

```sh
python verify.py
python compare.py
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp ../dim31-35-e8-exchanges/check_pairs.cpp -o check_pairs
export OMP_NUM_THREADS=8
./check_pairs 33 442810 points/d33.bin
./check_pairs 34 457070 points/d34.bin
./check_pairs 35 486836 points/d35.bin
```

[verify.py](verify.py) checks the [population ledger](claims.json) and checks the SHA-256 digests on export. Each point has squared norm 32. The maximum dot product between distinct points is 16, so the minimum angle is 60°. The [coordinate checker](../dim31-35-e8-exchanges/check_pairs.cpp) obtains the following counts directly from the exported rows.

| Dimension | Pairs checked | Pairs at 60° | Antipodal pairs |
| ---: | ---: | ---: | ---: |
| 33 | 98,040,126,645 | 708,234,856 | 221,405 |
| 34 | 104,456,263,915 | 719,130,918 | 228,535 |
| 35 | 118,504,402,030 | 743,784,984 | 243,418 |

Each row consists of one signed byte per dimension, with no header. For Euclidean coordinates, multiply the last entry in 33D by $\sqrt{8}$. In 34D map the last pair $(a,b)$ to $(\sqrt{8}a+\sqrt{2}b,\sqrt{6}b)$. The 35D basis is orthonormal. Divide the resulting vector by $\sqrt{32}$ for unit length.

## Counting the exchange

The files [d33.txt](d33.txt), [d34.txt](d34.txt) and [d35.txt](d35.txt) give complete lists of root words. Each line contains four hexadecimal bytes in the [block alphabet](../dim32-34-four-e8-blocks/#the-block-alphabet). The first group lists four-root words. Each following group lists triples for one [tail line](../dim33-35-e8-packets/) in certificate order. A zero byte marks the missing root. Groups are separated by a blank line.

Use the [same edge selection and tail rules](../dim33-35-e8-flexible-triangles/#how-to-reconstruct-the-points) as before. Each four-root word supplies 16 sign choices. Each triple supplies eight choices with each of two tail signs. An edge contributes eight points. The 24,000 axis and matched heavy points together with all available edges give a starting count of 377,280. The two poles per tail line and the 384 extra points in 35D stay fixed.

| Dimension | Four roots | Three roots by line | Missing equal edges | Missing distinct edges |
| ---: | ---: | --- | ---: | ---: |
| 33 | 3,421 | 800 | 97 | 154 |
| 34 | 3,303 | 703, 327, 729 | 71 | 80 |
| 35 | 3,056 | 512, 512, 693, 692, 693, 693 | 31 | 26 |

For $q$ four-root words, $t$ triples, $e$ missing edges and $m$ tail lines the population is

$$377280+16(q+t)-8e+2m+384\,\mathbf{1}_{d=35}.$$

In 35D the exchange adds 22 words on balance and costs ten more edges. The net gain is $22\cdot16-10\cdot8=272$. In 33D we accept a much larger edge loss to fit 100 more words.

| Dimension | Words removed | Words added | Missing edges before → after | Points kept | Points removed | Points added |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 33 | 164 | 264 | 58 → 251 | 427,666 | 15,088 | 15,144 |
| 34 | 284 | 324 | 75 → 151 | 439,990 | 17,048 | 17,080 |
| 35 | 530 | 552 | 47 → 57 | 453,340 | 33,224 | 33,496 |

[compare.py](compare.py) measures the point exchanges by intersecting the two sets of signed-byte rows in the same basis. A change of edge orientation can replace points even when the edge count stays constant.

## Search and proof

We scanned the $120^4$ four-root words and the $4\cdot120^3$ triples for each tail direction. We kept candidates close to the current solution, estimating the cost by twice the number of conflicting words plus a count of blocked edges. After successful exchanges we repeated the scan around the new selections.

At each of the $2,160\cdot8$ heavy pairs, a mask records which placements are forbidden by at least one selected word. Equal roots have three possible positions for the zero block. Distinct roots have three edges in each of two orientations. When several words forbid the same placement, removing one of them can leave it forbidden. We tracked the multiplicities and scored the surviving edges from the combined mask. In units of eight points the variable part of the score is $2(q+t)-e$.

We inserted a candidate, removed conflicting words and tested replacements among the newly available words. To search larger exchanges, we combined solutions of equal score and used Boolean optimization on the positions where they differed and nearby words. This is a heuristic search. The [shared reconstruction](../dim33-35-e8-flexible-triangles/verify.py) and [integer product check](../dim31-35-e8-exchanges/verify.py) prove the resulting lower bounds independently of those moves. Within one Cartesian product, distinct rows differ in a block by squared distance at least 32. Between products the minimum squared distance is the sum of the four block minima and the squared distance between the tails. The verifier checks this sum for every product pair.
