# Independent matchings on heavy lines give 277,078 points in dimension 31

This antipodal configuration raises the [previous 31D bound](../dim31-e7-hexagons/)
from 275,726 to **277,078**, a gain of **1,352**. It exceeds the 255,152 in
the [26 December comparison](../../../upper_bounds/cohn_20261226_2121.json)
by **21,926**. Each vector has squared norm 32. The maximum scalar product
between different vectors is 16.

## Why changing a matching helps

Consider one three-block product consisting of a heavy label and two root
labels. Each root has two opposite lifts. The heavy label has either eight
orthogonal lines or six in the section, with both signs on each line. Thus
each heavy line accounts for eight points of the product. A new four-root
word can conflict with some of these lines while leaving others untouched.

The previous construction chose the same edges of a cycle for all its
heavy lines. Here every line gets its own matching. Choosing different
edges on different lines is safe within the cycle because the heavy
contribution between different lines is zero. The two remaining roots
contribute at most 16 in total. The verifier checks all interactions
between products as well.

| Part | Previous points | New count | New points | Change |
| --- | ---: | ---: | ---: | ---: |
| Axial and two-heavy products | 16,398 | 70 products | 16,398 | 0 |
| One heavy line and two roots | 235,328 | 29,147 × 8 | 233,176 | −2,152 |
| Four roots | 24,000 | 1,719 × 16 | 27,504 | +3,504 |
| **Total** | **275,726** | | **277,078** | **+1,352** |

An equivalent count starts with the 29,424 edges available before any
four-root words are imposed. Of the 14,472 matchings, 14,196 retain their
maximum size, 275 lose one edge and one loses two. This leaves 29,147.

## Reproduce the result

Run the following commands in this directory with Python 3.10+ and NumPy.
The optional independent check uses C++17 and can run without OpenMP.

```sh
python verify.py --export points31.bin
g++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=16 ./check_pairs points31.bin
```

The file has 277,078 rows of 31 signed one-byte integers with no header.
**Multiply the last coefficient by $\sqrt{2}$** to get Euclidean
coordinates. Divide every coordinate by $\sqrt{32}$ for unit vectors.
The exact scalar product on the stored rows uses the diagonal weights
$(1,\ldots,1,2)$.

```python
import numpy as np
x = np.fromfile("points31.bin", dtype=np.int8).reshape(-1, 31).astype(float)
x[:, -1] *= np.sqrt(2)
x /= np.sqrt(32)
```

The C++ check reads the coordinates alone. Among **38,385,970,503**
unordered pairs it finds **376,136,456** contacts at scalar product 16
and **138,539** antipodal pairs.

## Reconstruction and search

The [block definitions](../dim31-e7-hexagons/construct.py) give three
copies of doubled $E_8$ and a fourth copy perpendicular to
$(-1,1,-1,1,1,1,1,1)$. The final block is isometric to doubled $E_7$.
We use the same local labels, the four axial products, the two-heavy
products, and the 1,680 hexagons and 480 triangles described in the
[earlier construction](../dim31-e7-hexagons/). Only the definitions
and the [shell routines](../dim31-e7-hexagons/saturation.py) are shared.
The earlier list of four-root words is unnecessary.

Each line of `four.txt` encodes a four-root product as four hexadecimal
bytes in block order. For each cycle and each opposite pair of lifts of
its heavy label, form the product on every edge using just that pair.
Discard empty products and those attaining a scalar product above 16
with a listed four-root product. Choose a largest matching of the remaining
edges, breaking ties by the first mask returned by `matchings` after
discarding unavailable edges. Merge the selected heavy lines on each
edge. This produces 6,842 Cartesian products including the fixed and
four-root products.

For discovery we started from the 1,500 previous four-root words. We
scored each proposed change by recomputing the affected matchings. A new
word earns 16 points, each lost edge costs eight, and any conflicting
four-root words must also leave. We optimized small sets of choices by
integer programming and used repeated insertion and removal searches
with occasional downhill steps. The list certifies a lower bound and
does not require the search to be repeated.

## Exact checks

The Python verifier tabulates maximum scalar products between actual
lift sets, including the subsets retained on partially filled edges.
For two different products the maximum is the sum of four local maxima.
Inside one product a change of lift in any block reduces the scalar
product by at least 16. The verifier also reconstructs every coordinate,
checks every norm and compares the SHA-256 digest with `claims.json`.

A separate insertion test covers all **2,670,280,398** vectors of squared
norm 32 in the same product lattice. The fixed products exclude all
possibilities with a block of squared norm above 16 and all two-heavy
possibilities. For a heavy block and two roots the test visits each
individual heavy line. If a retained product can match that heavy lift,
any positive root contribution already violates the bound. The remaining
possibilities are tested against the actual retained products. For four
roots the three-block tests leave 10,220 words, all excluded by the
retained four-root products. This proves saturation for this particular
shell and configuration. It leaves exchanges and other constructions open.
