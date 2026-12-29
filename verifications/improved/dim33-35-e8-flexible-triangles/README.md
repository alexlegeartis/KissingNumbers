# Movable equal roots on four E8 blocks

The largest gain is in **35D**. Taking six families of triples from a 36D code and refitting the four blocks gives **486,564 points**, up **4,336** from the [previous construction](../dim33-35-e8-partial-triangles/). The table compares these lower bounds with [Y. Yu’s December 29 LoopOPT table](https://github.com/YUYING07/LoopOPT/blob/8ef4d20c1408b97438bc57200bfe24f7c7425047/assets/kissing-numbers/comparison.md).

| Dimension | Previous here | LoopOPT | Here | Gain here | Gain over Yu |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 33 | 442,594 | 442,530 | **442,754** | +160 | +224 |
| 34 | 456,590 | 456,534 | **457,038** | +448 | +504 |
| 35 | 482,228 | 482,140 | **486,564** | +4,336 | +4,424 |

## Verification

Run the following commands in this directory. The first takes Python 3.10+ and NumPy and proves all three bounds. The other commands compare with the previous codes, export the coordinates to a fresh directory, and check all **320,828,988,850** unordered pairs within the three files.

```sh
python verify.py
python compare.py
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp ../dim31-35-e8-exchanges/check_pairs.cpp -o check_pairs
export OMP_NUM_THREADS=8
./check_pairs 33 442754 points/d33.bin
./check_pairs 34 457038 points/d34.bin
./check_pairs 35 486564 points/d35.bin
```

[verify.py](verify.py) reconstructs the point sets from [d33.txt](d33.txt), [d34.txt](d34.txt) and [d35.txt](d35.txt). It checks the [population ledger](claims.json), including the SHA-256 digests on export. Each row has squared norm 32. The maximum dot product between distinct points is 16. The [coordinate checker](../dim31-35-e8-exchanges/check_pairs.cpp) works directly on the signed bytes. OpenMP is optional.

| Dimension | Pairs checked | Pairs at 60° | Antipodal pairs |
| ---: | ---: | ---: | ---: |
| 33 | 98,015,330,881 | 710,902,064 | 221,377 |
| 34 | 104,441,638,203 | 719,921,366 | 228,519 |
| 35 | 118,372,019,766 | 743,381,760 | 243,282 |

[compare.py](compare.py) takes the intersection of the old and new sets in the same coordinate basis. In 35D more than half of the points change.

| Dimension | Kept | Removed | Added |
| ---: | ---: | ---: | ---: |
| 33 | 426,570 | 16,024 | 16,184 |
| 34 | 395,870 | 60,720 | 61,168 |
| 35 | 200,988 | 281,240 | 285,576 |

## How to reconstruct the points

Use the [four E8 blocks and their lift sets](../dim32-34-four-e8-blocks/#the-block-alphabet). A root label gives two opposite vectors of squared norm 8. A heavy label gives eight antipodal pairs of squared norm 16. Keep the 24,000 points on the axes and matched pairs of heavy labels. Use all combinations of lifts in each specified product.

Each line of the certificate is four hexadecimal bytes. The first group gives **all** the four-root words, including any retained from the old frame. Successive groups separated by blank lines give three-root words with zero in the missing block, one group per tail line. Each listed word supplies 16 points, taking both signs of the tail for a three-root word. A four-root word has zero tail.

### Choosing edges

Start with the [triangle choices](../dim32-e8-alternating-forms/verify.py) for each heavy position $i$ and each pair of root labels. Work independently on each of the eight antipodal pairs of the heavy label. An edge puts the two roots in two of the other three blocks and leaves the third block zero. It supplies eight points. To test it against a listed word, sum the absolute inner products over the four blocks using one representative from each pair. The tail of an edge is zero. Keep only edges for which every sum is at most 16.

* **Equal roots.** Write $a$ for the repeated label. The heavy label is $a\bmod 16$. Choose the first compatible zero position among $i\oplus 2$, $i\oplus 1$, $i\oplus 3$, where $\oplus$ is bitwise XOR. Leave the pair unused when all three positions fail. The earlier rule always used $i\oplus 2$. Allowing the other positions admits many more words with a repeated root.
* **Distinct roots.** Use the [partial triangle rule](../dim33-35-e8-partial-triangles/). Try both orders on the three cyclic edges. Use one complete order for all eight pairs if possible. Otherwise use the order with more surviving edges on each pair, preferring the first in a tie. If both orders allow only the same single edge, use both on it. The two labels are orthogonal. Count every missing edge against the full three, including cases where more than one edge is missing.

The full triangles give $480\cdot8$ equal-root edges and $1680\cdot8\cdot3$ distinct-root edges. Together with the axes and matched pairs this gives 377,280 points before deletions. The column of moved edges counts only equal-root edges retained in a different position. Moving one has zero cost.

| Dimension | Four roots | Three roots by line | Moved edges | Missing equal | Missing distinct |
| ---: | ---: | --- | ---: | ---: | ---: |
| 33 | 3,358 | 763 | 580 | 42 | 16 |
| 34 | 3,268 | 701, 332, 721 | 797 | 59 | 16 |
| 35 | 3,032 | 510, 512, 694, 693, 694, 694 | 1,013 | 17 | 30 |

With $q$ four-root words, $t$ three-root words, $m$ tail lines and $e$ missing edges of both kinds, the population is

$$377280+16(q+t)-8e+2m+384\,\mathbf{1}_{d=35}.$$

### Tails and distances

The [tail lines](../dim33-35-e8-packets/) in certificate order are given below. For every line with representative $u$ include the two poles with zero body and tail $\pm 2u$.

* In 33D use $(1)$ in a basis of squared length 8.
* In 34D use $(1,0),(0,1),(1,-1)$ with Gram matrix $\left(\begin{smallmatrix}8&4\\4&8\end{smallmatrix}\right)$.
* In 35D use $(2,2,0),(-2,2,0),(2,0,2),(-2,0,2),(0,2,2),(0,-2,2)$ in orthonormal coordinates. Also pair heavy label 16 in any one block with $\pm4$ along any one tail axis, with zeros elsewhere. This supplies $4\cdot16\cdot6=384$ points.

The exported files have no header. Read one signed byte per dimension. To obtain Euclidean coordinates, multiply the last entry in 33D by $\sqrt8$, or map the last pair $(a,b)$ in 34D to $(\sqrt8 a+\sqrt2 b,\sqrt6 b)$. Then divide the full vector in any dimension by $\sqrt{32}$ for unit length.

The [product check](../dim31-35-e8-exchanges/verify.py) handles each heavy subset as a separate lift set. It checks every norm and the minimum distance inside each factor. Distinct points of one Cartesian product differ in at least one factor by squared distance at least 32. Between two products the minimum squared distance is the sum of the four factor minima and the squared distance between the tails. The verifier evaluates this for every product pair with integer arithmetic. This proves an angle of at least 60° independently of the search.

## Search

In 33D and 34D we allowed exchanges in the old four-root frame as well as on the tail lines. A selected word prohibits some of the placements on individual heavy pairs. The search scored each word at two units and each missing edge at minus one, in units of eight points. Several words can prohibit the same edge, so their combined cost can be smaller than the sum of their individual costs. We used local Boolean optimization with explicit conflicts between words and the joint cost of blocked edges.

For **35D**, take the twelve lines of the [36D construction at fcad470](https://github.com/alexlegeartis/KissingNumbers/tree/fcad47064b5db2695f85beaeec0aae2c003cdb5a/verifications/improved/dim36-e8-reoriented-triangles/) in its zero-based order. They split into three orthogonal frames $\{0,1,10,11\}$, $\{2,3,8,9\}$ and $\{4,5,6,7\}$. Between frames the absolute dot product is 4. Choosing two lines from each frame gives precisely the absolute dot products of the six 35D lines. Both signs occur, so this is enough to transfer all their triples. Use the 35D poles and the 384-point layer described above.

We ranked the $6^3=216$ choices by opportunities to insert four-root words and optimized a subset of them. The successful choice was **0, 10, 2, 9, 4, 7**, in that order. With 2,960 four-root words, 3,792 triples and 16 missing edges the seed gives **485,580** points. The final exchange removes 409 listed words and inserts 486, while the missing edges rise from 16 to 47. This adds $77\cdot16-31\cdot8=984$ points. The certificate gives the resulting words directly.
