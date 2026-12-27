# Split triangles on four E8 blocks

This antipodal configuration gives **431,824 points in 32 dimensions**, a gain of **976** over [430,848](../dim32-e8-alternating-forms/). The two configurations have 362,176 points in common. The exchange removes 68,672 points and adds 69,648.

The extra freedom comes from the eight antipodal pairs in each heavy factor. Each pair can carry its own orientation of a triangle. This allows 529 extra four-root words, up from 468. The triangle layer keeps its size.

[Two further checks](optimality.md) give a sharp bound on this lattice shell. Keeping a specified 102,624 points allows at most 329,200 more. Independently, deleting up to 24 arbitrary points never allows a gain on the shell. Both checks allow individual signed points. Run [optimality.py](optimality.py) for the completion bound. Add `--exchanges 24` to compile and run [the individual exchange search](exchanges.cpp).

## Replay

Run `python verify.py` here with Python 3.10+ and NumPy. [The verifier](verify.py) reconstructs the orientations from [529 four-byte words](extra.txt) and checks the [population ledger](claims.json), squared norms, all product distances and saturation of the lattice shell. It reuses the [E8 alphabet](../dim32-34-four-e8-blocks/verify.py), the [two alternating forms](../dim32-e8-alternating-forms/verify.py) and the [shell routines](../dim32-34-e8-tournaments/saturation.py). The earlier lists of extra words are unnecessary.

For a separate coordinate check, use a fresh output directory and a C++17 compiler. OpenMP is optional.

```sh
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs points/d32.bin
```

The file contains 431,824 rows of 32 signed bytes, without a header. [The direct checker](check_pairs.cpp) reads the coordinates alone. Every squared norm is 32. Among **93,235,767,576** unordered pairs, **704,155,040** attain the maximum inner product 16. Divide the coordinates by $\sqrt{32}$ for unit vectors.

## Construction

Use four copies of the doubled E8 lattice $L$. Its vectors are integer octuples of common parity with coordinate sum divisible by four. A byte $x+16s$ denotes two four-bit vectors. Addition of the four-bit vectors means XOR. A root label has $x\cdot s=1$ and lifts to two opposite vectors of squared norm 8. Every other nonzero label is heavy and lifts to 16 vectors of squared norm 16. Zero lifts to zero.

| Layer | Choices | Points per choice | Points |
| --- | ---: | ---: | ---: |
| Twice the local roots in one position | 4 | 240 | 960 |
| Same heavy label $16s$ in two positions, $s\ne0$ | 90 | 256 | 23,040 |
| Heavy label with two identical root labels | 480 | 64 | 30,720 |
| Heavy antipodal pair and a triangle with distinct root labels | 1,680 × 8 | 24 | 322,560 |
| Four roots from the frame | 2,880 | 16 | 46,080 |
| Four roots from the extra words | 529 | 16 | 8,464 |

Use the [frame defined by the alternating forms](../dim32-e8-alternating-forms/#a-frame-of-2880-four-root-words) with columns $(8,4,2,1)$ and $(12,8,1,3)$. Read each line of `extra.txt` as four hexadecimal bytes in order, once. For every four-root word use the full product of its four lift sets.

Number the positions from zero to three. For every choice of heavy position $i$ and root $a=x+16s$, put $x$ at $i$, zero at the opposite position and $a$ at both neighbors.

For each unordered pair of distinct roots $a=x+16s$ and $b=x+16t$, put $h=x+16(s+t)$ at $i$. There are $4\cdot15\binom{8}{2}=1680$ such comparisons. The other three positions in increasing order form a directed cycle. On each edge put $a$ at the start, $b$ at the end and zero at the unused position. The default order puts first the label with zero at the least significant differing bit. The other orientation reverses the order on all three edges.

Partition the 16 lifts of $h$ into eight pairs $\{v,-v\}$. **Choose the orientation separately for each pair.** Each edge then contributes $2\cdot2\cdot2=8$ points from that pair. Distinct pairs of the same heavy label are orthogonal. Their heavy inner product is zero and their two light blocks can contribute at most 16 in total.

For a given pair, forbid an orientation if any of its three edges can have inner product above 16 with a four-root word. To compute the maximum, sum absolute inner products of local representatives. All signs occur independently. Use a single orientation for all eight pairs whenever possible, preferring the default on ties. In **256** comparisons the four-root words force both orientations on disjoint sets of pairs. For those comparisons reverse just the pairs that forbid the default.

## Checks and scope

The verifier groups together pairs with the same orientation in each comparison. This gives **9,791 Cartesian products**. It checks distances directly on the integer lifts. Within each product, changing one lift costs at least 32 in squared distance. For different products, the minimum squared distance is the sum of the four local minima.

The shell check treats the eight pairs separately when testing possible insertions with a heavy block. For each fixed heavy vector, a matching heavy vector and a matching root already give inner product 24. After the two-block constraints at most one position can still carry an unmatched root. For four-root candidates the check uses the actual subsets of heavy lifts in every triangle. Of $120^4=207,360,000$ root words, 35,219 survive the triangles and all are blocked by selected four-root products. Together with the axial checks this rules out inserting any single point among the **4,858,169,280** vectors of squared norm 32 in $L^4$.

## Search

Run `python pool.py` to rebuild the fixed-frame conflict graph. Add `--export graph.npz` to save four-byte rows in `words`, unordered index pairs in `edges` and the certificate indices in `selected`. Indices start at zero.

The frame fixes 960 comparisons completely and leaves 720 free. Projecting onto the fixed triangles leaves 268,800 words. Testing against the frame leaves 40,800. For each remaining comparison and each orientation record an eight-bit mask of forbidden antipodal pairs. Discard a word if both orientations are forbidden on the same pair. This leaves **15,120 candidates**.

Two words conflict if their products violate the distance bound or if their masks forbid opposite orientations on a common pair. The graph has **2,769,960 edges**, down from 2,999,880 with uniform orientations. We searched for independent sets by replacing conflicting words and refilling the selection, allowing temporary losses. We also exchanged whole groups supported on three low nibbles $x,z,x+z$ with $Mx\cdot z=Nx\cdot z=0$. The final set has 529 words.

Run `python pool.py --check-exchanges` to repeat the [connected exchange check](../dim32-e8-alternating-forms/#search-and-scope). With the frame fixed, no gain is possible by removing up to seven selected extra words and refilling. The test visits 220,601 connected unions of blocker sets. The separate [individual exchange test](optimality.md#arbitrary-exchanges-of-individual-points) allows deletions from all layers.
