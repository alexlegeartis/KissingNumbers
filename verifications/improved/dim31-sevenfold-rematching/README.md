# An order-seven search gives 277,590 points in 31 dimensions

The [previous independent matchings](../dim31-e7-line-matchings/) give
277,078 points. Keeping the same three $E_8$ blocks and $E_7$ section,
we replaced almost all the four-root words. Only 40 of the previous
1,719 survive. The new configuration gains **512 points**. It exceeds
the [26 December table](../../../upper_bounds/cohn_20261226_2121.json)
by 22,438.

| Part | Previous | New | Point difference |
|---|---:|---:|---:|
| Axial and two-heavy products | 16,398 | 16,398 | 0 |
| Heavy lines with two roots | 29,147 × 8 | 29,285 × 8 | +1,104 |
| Four roots | 1,719 × 16 | 1,682 × 16 | −592 |
| **Total** | **277,078** | **277,590** | **+512** |

A four-root word can prohibit several choices of heavy line. The objective
in units of eight points is therefore twice the number of four-root words
plus the number of retained edges over all heavy lines. At the final
solution, 14,333 of the 14,472 matchings attain their individual capacity.
The other 139 lose one edge each, leaving $29,424-139=29,285$.

## How to reproduce it

Run from this directory with Python 3.10+ and NumPy. The independent
coordinate test uses C++17. OpenMP is optional.

```sh
python verify_orbits.py --export points31.bin
g++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=12 ./check_pairs points31.bin
```

The export contains 31 signed one-byte integers per row, with no header.
**Multiply the last entry by $\sqrt{2}$** to get Euclidean coordinates.
Then divide every coordinate by $\sqrt{32}$ for unit vectors.

```python
import numpy as np
x = np.fromfile("points31.bin", dtype=np.int8).reshape(-1, 31).astype(float)
x[:, -1] *= np.sqrt(2)
x /= np.sqrt(32)
```

## The seed and the final exchange

Each line of `seed.txt` or `four.txt` encodes the four root labels
as four hexadecimal bytes in block order. Write a label as $x+16y$,
where $x,y$ are four-bit vectors and bit zero is the first coordinate.
Over $\mathbb F_2$, let $M$ send the ordered basis $(2,4,9,10)$ to
$(4,9,6,10)$. Apply $(x,y)\mapsto(Mx,M^{-T}y)$ to all four labels.
This permutation has order seven, preserves $x\cdot y$, and fixes the
label 154 of the normal to the section.

We first searched over whole orbits. Adding an orbit requires removing
conflicting orbits and recomputing the affected line matchings. The
supplied seed uses 245 orbits and already improves the old count by 80.
Next we let individual words enter and leave. In the last step we held
the words shared with a transformed copy fixed and optimized the other
choices and nearby candidates together. Dropping 52 words in exchange
for 105 more edges gained the last eight points. The resulting list has
169 complete orbits plus 499 words in incomplete orbits.

| Stage | Four-root words | Edges | Points |
|---|---:|---:|---:|
| `seed.txt` | 1,715 | 29,165 | 277,158 |
| Individual word exchanges | 1,734 | 29,180 | 277,582 |
| `four.txt` | 1,682 | 29,285 | 277,590 |

## What is checked

The [block definitions](../dim31-e7-hexagons/construct.py) and
[matching code](../dim31-e7-line-matchings/verify.py) reconstruct each
list independently. Each heavy line consists of two opposite lifts.
For every line in every cycle, discard edges incompatible with the
four-root list, choose a largest matching of the remaining edges and
combine lines on the same edge into a Cartesian product. The verifier
checks the seed and all 7,069 final products using the maximum scalar
product between their actual lift sets.

The [shell test](../dim31-e7-hexagons/saturation.py) covers all
2,670,280,398 vectors of squared norm 32 in this product lattice.
The three-block tests leave 8,768 four-root words, each excluded by a
selected four-root word. No further single insertion from this shell
is possible. The test leaves exchanges and other shells open.

The C++ test reads just the raw coordinates and uses integer weights
$(1,\ldots,1,2)$. It checks all **38,527,965,255** unordered pairs,
finds **379,985,816** contacts at scalar product 16 and **138,795**
opposite pairs, and confirms the maximum scalar product is 16.
