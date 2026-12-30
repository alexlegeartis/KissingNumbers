# 547,720 kissing points in 36 dimensions

Exchange 137 root products for 164 and choose the two-root triangles separately on each heavy line. Compared with [547,416](../dim36-e8-reoriented-triangles/), the 27 extra products contribute 432 points and the triangles lose 128. The net gain is **304**.

| Layer | Points |
|---|---:|
| Axial roots and pairs from matched frames | 24,000 |
| Triangles with one heavy line and two root lines | 44,128 × 8 |
| Four roots | 2,971 × 16 |
| Three roots with a short tail | 7,600 × 16 |
| Poles and long tails | 1,560 |
| **Total** | **547,720** |

## Reproduce the construction

Run [verify.py](verify.py) in this directory with Python 3.10+ and NumPy, with assertions enabled. It reuses the [four-block geometry](../dim32-e8-split-triangles/), the [previous 36D code](../dim36-e8-reoriented-triangles/) and the [product checker](../dim31-35-e8-exchanges/). No optimizer is needed.

```sh
python3 verify.py
```

Start from the 2,960 four-root products and 7,584 triples before the final trimming step in the preceding construction. Each line in [exchange36.txt](exchange36.txt) begins with a deletion or insertion sign. The five hex bytes are four block labels followed by a tail index. Index 12 means no tail. For indices 0 through 11 use both signs of $2(e_j\pm e_i)$ in increasing order of $i=1,2,3$, then $0\le j<i$, plus before minus. The four lines 0, 1, 10 and 11 carry 512 triples each. The other eight carry 694 each.

For equal roots, try the old empty position first, then the two alternatives in increasing order. This relocates 96 heavy lines without losing any. For each of the 1,680 other choices, test both cycles separately on each of the eight heavy lines. Where neither cycle fits, check compatible subsets of the six directed edges in decreasing order of size. This loses 32 of 44,160 products. The final 24,037 records represent Cartesian products. Every vector has squared norm 32. The checker maximizes the inner product in each factor independently and also checks distinct lifts of the same record.

## Coordinates and a conditional maximum

The optional export uses a new directory. Each row is 36 signed bytes, without a header. Divide by $\sqrt{32}$ for unit vectors. The independent [pairs.cpp](pairs.cpp) replay reads only coordinates. Among 149,998,325,340 pairs it finds maximum product 16, 803,134,112 contacts and 273,860 antipodal pairs. [claims.json](claims.json) includes the coordinate digest.

```sh
python3 verify.py --export work
g++ -std=c++20 -O3 -fopenmp pairs.cpp -o work/pairs
OMP_NUM_THREADS=8 work/pairs work/d36.bin
python3 bound.py work
g++ -std=c++20 -O3 -fopenmp bound.cpp -o work/bound
OMP_NUM_THREADS=8 work/bound work/tables.bin
OMP_NUM_THREADS=8 work/pairs work/d36-whole.bin 547544
```

[bound.py](bound.py) checks the independent description in [best.npz](best.npz) against the exported points as an unordered set. It also expands [whole.npz](whole.npz), an alternative with all 44,160 triangle products and 547,544 points. The resulting difference of 176 is specific to these two configurations.

[bound.cpp](bound.cpp) checks the finite exclusions in the [conditional maximum proof](BOUND.md). Hold 157,048 specified points fixed. Even replacing the other 390,672 simultaneously with individual points from $(2E_8)^4\times\mathbb R^4$ cannot improve the count. Removing the fixed subset or changing the ambient block family remains open.
