# Exchanges of root products in dimensions 31–35

The five antipodal codes below improve the preceding repository counts in every dimension. Four also improve [Y. Yu’s first LoopOPT results](https://github.com/YUYING07/LoopOPT/blob/main/assets/kissing-numbers/comparison.md) listed in [Henry Cohn’s table](https://cohn.mit.edu/kissing-numbers/) on 29 December 2026. **32D is a tie** with a different contact count. See [partial triangles](../dim33-35-e8-partial-triangles/) for the response to Yu’s subsequent 33–35D update. Each result is a constructive lower bound.

| Dimension | Earlier here | Yu | Here | Change from Yu | Unordered pairs checked | Pairs at 60° |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 277,590 | 277,598 | **277,606** | +8 | 38,532,406,815 | 380,519,352 |
| 32 | 431,824 | 431,840 | **431,840** | 0 | 93,242,676,880 | 704,278,608 |
| 33 | 439,490 | 442,370 | **442,386** | +16 | 97,852,465,305 | 712,045,072 |
| 34 | 455,110 | 456,454 | **456,470** | +16 | 104,182,202,215 | 722,176,358 |
| 35 | 481,100 | 481,996 | **482,028** | +32 | 116,175,255,378 | 743,214,936 |

The earlier codes are [the sevenfold construction](../dim31-sevenfold-rematching/), [split triangles](../dim32-e8-split-triangles/) and [three-root packets](../dim33-35-e8-packets/). The search used Yu’s public certificates as starting data. All five final lists and their verification are independent of access to the archive.

The [later 32D construction](../dim32-e8-trimmed-triangle/) raises the count to **431,848**. It replaces 154 of the 530 extra words and changes the triangle layer.

## Replay

From this directory run `python verify.py` with Python 3.10+ and NumPy. Use `--dimension 35` to check just 35D. The verifier uses the reconstruction routines in the adjoining directories. [The ledger](claims.json) includes a SHA-256 digest of every coordinate file. To regenerate all files in a new directory, verify the digests and run a separate coordinate-only check, use

```sh
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
export OMP_NUM_THREADS=8
./check_pairs 31 277606 points/d31.bin
./check_pairs 32 431840 points/d32.bin
./check_pairs 33 442386 points/d33.bin
./check_pairs 34 456470 points/d34.bin
./check_pairs 35 482028 points/d35.bin
```

OpenMP is optional. [The C++ checker](check_pairs.cpp) reads the signed bytes, checks the file size and all norms, and computes every unordered scalar product. It requires maximum 16 and exactly half as many antipodal pairs as points. All five runs together cover 449,985,006,593 pairs.

Each file contains one signed byte per coefficient in row order, with no header. For Euclidean coordinates apply the indicated transformation and divide the entire row by $\sqrt{32}$.

* In 31D multiply the last coefficient by $\sqrt{2}$.
* In 32D and 35D use the coefficients directly.
* In 33D multiply the last coefficient by $\sqrt{8}$.
* In 34D replace the last two coefficients $(a,b)$ by $(\sqrt{8}a+\sqrt{2}b,\sqrt{6}b)$. The Gram matrix is $\left(\begin{smallmatrix}8&4\\4&8\end{smallmatrix}\right)$.

Both checks use integers. Before normalization each squared norm is 32 and each squared distance between distinct points is at least 32. Hence each off-diagonal scalar product is at most 16. After normalization the bound is $1/2$.

## How to read the certificates

A row in `d31.txt` through `d35.txt` is a word of four hexadecimal bytes. Each nonzero root byte $x+16s$ has $x\cdot s=1$ over the binary field, with $x,s$ viewed as four-bit vectors. It denotes two opposite lifts of squared norm 8 in doubled E8. The four-root product contains all 16 independent choices of signs. Other nonzero bytes in the generated part of the construction are heavy labels of squared norm 16. A zero byte is the origin. The [alphabet implementation](../dim32-34-four-e8-blocks/verify.py) specifies the coordinate convention.

### 31D

Use the [line matching construction](../dim31-e7-line-matchings/) with the last E8 block cut to E7. Keep the 16,398 axial and two-heavy points. For a heavy position and two roots $a,b$ with common low nibble $x$, the heavy label is the bitwise XOR of $x,a,b$. Cycle through the other three positions with alternating roots. This gives six possible edges, or three if $a=b$. Each edge places the two roots at its endpoints.

For each opposite pair of lifts of the heavy label, discard edges with missing factors or excessive inner products against the selected four-root words. Take a maximum matching of the remaining cycle edges on this line. Each retained edge contributes eight points. The search varied subsets of four-root words with a cost for each lost edge, then rebuilt all 14,472 matchings.

The exchange removes 11 of Yu’s four-root words and adds six. The number of retained edges rises from 29,324 to 29,335. The net change is $11\cdot8-5\cdot16=8$, giving

$$16{,}398+29{,}335\cdot8+1{,}658\cdot16=277{,}606.$$

### 32–35D

Keep the [2,880-word frame](../dim32-e8-alternating-forms/) and the [triangle rule](../dim32-e8-split-triangles/). Each heavy pair can use either orientation subject to the requests from all four-root and three-root products. For each of 1,680 comparisons the verifier rejects conflicting requests on any one of its eight heavy lines. The common population before the extra words is

$$4\cdot240+90\cdot256+480\cdot64+1{,}680\cdot8\cdot3\cdot8+2{,}880\cdot16=423{,}360.$$

The lists `d32.txt` through `d35.txt` supply only the extra four-root products. In `lines33.txt` through `lines35.txt`, a blank line separates successive tail directions $u$. Each row has three roots and a zero, with all eight body signs and both tails $\pm u$. Each direction also contributes the two poles $\pm2u$ with zero body. Use the directions below in the given order.

| Dimension | Extra four-root words | Directions | Three-root words per direction |
| ---: | ---: | --- | --- |
| 32 | 530 | none | none |
| 33 | 481 | 1 | 708 |
| 34 | 448 | (1,0), (0,1), (1,−1) | 638, 323, 660 |
| 35 | 407 | (2,2,0), (−2,2,0), (2,0,2), (−2,0,2), (0,2,2), (0,−2,2) | 672, 669, 641, 642, 310, 301 |

In 35D also use the heavy label 16 in any one block, zero elsewhere, with a tail of $\pm4$ along any one of the three coordinate axes. This adds $4\cdot16\cdot6=384$ points. For $q$ extra four-root words, $t$ three-root words and $m$ directions, the total is $423{,}360+16(q+t)+2m$, plus the 384 points in 35D.

The search joined two candidate words by a conflict if their maximum body scalar product plus the absolute tail scalar product exceeded 16, or their orientation requests disagreed on a heavy pair. In 33–35D we replaced conflicting words and optimized subsets while holding the other products fixed. In 32D we combined selections from five groups of low nibbles, $\{1,2,3\}$, $\{4,8,12\}$, $\{5,11,14\}$, $\{6,9,15\}$ and $\{7,10,13\}$, with compatible words meeting two different groups.

[The verifier](verify.py) checks the finished products directly. Within a product, distinct lifts differ in at least one factor by squared distance at least 32. Between products, sum the minima for the individual factors and add the exact squared tail distance. This checks every pair of products and excludes duplicates, regardless of how the lists were found.

## Comparison data

The reference is [Y. Yu, *LoopOPT*, 2026](https://github.com/YUYING07/LoopOPT), [coordinate archive](https://github.com/YUYING07/LoopOPT/blob/main/assets/kissing-numbers/loopopt-kissing-d02-d35.zip), SHA-256 `8de68564d345d52a15cb409ad00d85d6a7abe56a805e56d24285306055b1b3d7`. In 32–35D, decode each eight-coordinate block and interchange the two four-bit fields of each root label to compare the lists in the same convention. The resulting frame agrees in all four dimensions. Rebuild triangle orientations from the new choices.

| Dimension | Four-root words removed / added | Three-root words removed / added, by direction |
| ---: | ---: | --- |
| 31 | 11 / 6 | none |
| 32 | 367 / 367 | none |
| 33 | 56 / 56 | 32 / 33 |
| 34 | 16 / 17 | 62 / 63, 39 / 35, 91 / 94 |
| 35 | 39 / 38 | 111 / 113, 119 / 119, 99 / 99, 106 / 107, 15 / 14, 18 / 19 |

For this optional comparison, [compare.py](compare.py) reads only data from the specified revision. To reproduce the exchange counts and the 32D contact comparison, run

```sh
python compare.py loopopt-kissing-d02-d35.zip --save32 yu32.bin
./check_pairs 32 431840 yu32.bin
```

Yu’s 32D code has 704,262,032 unordered pairs at angle 60°. The new code has 704,278,608. This invariant distinguishes the two codes up to orthogonal transformations and relabeling. Both give the same lower bound.
