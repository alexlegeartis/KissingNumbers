# Two alternating forms on four E8 blocks

This antipodal configuration gives **430,848 points in 32 dimensions**. It preserves 209,200 points of the [428,480-point configuration](../dim32-34-e8-tournaments/), replaces 219,280 points with 221,648, and gains **2,368**. The four-root layer grows from 3,200 to 3,348 words. The triangle layer changes 2,634 of its 5,520 words.

## Replay

Run `python verify.py` in this directory with Python 3.10+ and NumPy. [The verifier](verify.py) reconstructs the words from two binary linear maps and [468 extra words](extra.txt). It checks the [population ledger](claims.json), the local lifts, all product distances and saturation of the 32D lattice shell. It uses the [four-block alphabet](../dim32-34-four-e8-blocks/verify.py), [product check](../dim32-34-e8-tournaments/verify.py) and [shell test](../dim32-34-e8-tournaments/saturation.py). Neither earlier list of four-root words is needed.

For a separate coordinate check, use a fresh output directory and a C++17 compiler. OpenMP is optional.

```sh
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs points/d32.bin
```

The file contains 430,848 consecutive rows of 32 signed bytes, without a header. [The direct check](check_pairs.cpp) reads the coordinates alone. Every squared norm is 32. Of the **92,814,784,128** unordered pairs, **702,329,680** attain the maximum inner product 16. Divide the coordinates by $\sqrt{32}$ for unit vectors.

## Products

Use four copies of the doubled E8 lattice $L$ consisting of integer octuples of common parity with sum divisible by four. A byte $x+16s$ denotes two four-bit vectors $x,s$ in the [block alphabet](../dim32-34-four-e8-blocks/#the-block-alphabet). Binary sums below are XOR. A word means the full product of its four lift sets.

The zero label lifts to zero. A root label has $x\cdot s=1$, weight one and two lifts. All other nonzero labels have weight two and 16 lifts. Each lift has squared norm eight times its weight. The axial group consists of twice the 240 local roots.

| Sorted weights | Words | Points per word | Total |
| --- | ---: | ---: | ---: |
| 0004 | 4 | 240 | 960 |
| 0022 | 90 | 256 | 23,040 |
| 0112 | 5,520 | 64 | 353,280 |
| 1111 | 3,348 | 16 | 53,568 |

Put the axial group in one block at a time. For 0022 put the same label $16s$ with $s\ne0$ in any two blocks.

## A frame of 2,880 four-root words

Use the linear maps $M,N$ with columns $(8,4,2,1)$ and $(12,8,1,3)$ in least-significant-bit order. Write $m(x,z)=Mx\cdot z$ and $n(x,z)=Nx\cdot z$. The two forms and their sum are nondegenerate and alternating.

For each $1\le x<z\le15$, let $P(x,z)$ be the four solutions of $x\cdot s=1$ and $z\cdot s=0$. Choose a pair of labels over $x$ and another over $z$ by the following rules. Write the resulting row as $(a,b,c,d)$ for shift zero or $(d,a,b,c)$ for shift one. In either case also use the row rotated two places.

* If $m=n=0$, take any equal pair $a=b=x+16s$ with $s\in P(x,z)$ and independently any equal pair over $z$ from $P(z,x)$. Use both shifts. This gives $15\cdot16\cdot2\cdot2=960$ words.
* If $m=1$, use shift $n$. Select one directed edge on each of $P(x,z)$ and $P(z,x)$ as specified below. All 16 choices per pair give $60\cdot16\cdot2=1,920$ words.
* For $m=0,n=1$ the frame uses no rows.

To orient the cycle on $P(x,z)$, take the least positive $k\ne x$ with $m(x,k)=n(x,k)=0$ and the least positive $q$ with $m(x,q)=0$, $n(x,q)=1$. Take the directed edge $s\to t$ when

$$
s+t\notin\langle Mx,Nx\rangle,\qquad k\cdot s=q\cdot(s+t).
$$

It contributes $(x+16s,x+16t)$. Interchange $x,z$ for the other cycle. The verifier checks that each plane has a directed four-cycle.

Finally add each row of [extra.txt](extra.txt) **once**, reading four hexadecimal bytes in order. Among these 468 rows, 360 have two occurrences of each of two low nibbles. The other 108 have three occurrences of one low nibble and one of another.

## Triangles with independent orientations

Choose a heavy position $i$. For a root $a=x+16s$, put $x$ at $i$, zero at the opposite position and $a$ at both neighbors.

For each unordered pair of distinct roots $a=x+16s$ and $b=x+16t$, put $x+16(s+t)$ at $i$. Read the three other positions cyclically in increasing order. For each of the three directed edges put $a,b$ on that edge and zero at the unused position. The second option reverses $a,b$ on **all three** edges. This makes $4(120+3\cdot420)=5,520$ words.

Choose an option independently for every $i$ and every pair. Keep an option only if, against each four-root word, each of its three words has sum of weights of coordinatewise label differences at least four. Exactly 1,631 of 1,680 comparisons are forced. For a tie put the label with zero at the least significant differing bit first. For 96 of the 420 unordered pairs the orientation depends on $i$.

## Search and scope

The optional command `python pool.py` rebuilds the conflict graph for this frame. Run `python pool.py --export graph.npz` to save the four-byte candidate rows in `words`, unordered index pairs in `edges` and the certificate indices in `selected`. Indices start at zero.

The frame fixes 960 comparisons. Together with the 480 equal-pair triangles they determine 3,360 triangle words. Testing the four projections against these words reduces $120^4$ four-root candidates to 268,800. Testing against the frame leaves 40,800. Discarding candidates that forbid both options of a remaining comparison leaves **15,120**.

Join candidates if their difference has weight below four or if they require opposite options for some comparison. The graph has **2,999,880 edges**. We searched for independent sets by replacing conflicting words and refilling the selection, occasionally accepting a smaller set. [The replay](pool.py) verifies the 468 selected vertices and checks that no further vertex can be inserted.

Run `python pool.py --check-exchanges` to rule out gains from removing **up to seven of the 468 extra words** with the frame fixed. Each outside vertex has a nonempty set of neighbors among the selected words. In a smallest improving exchange, these neighbor sets cover all removals and are connected by overlap. Otherwise an unused removal could be spared or some component by itself would give a gain. The check enumerates all 220,958 such connected unions of size at most seven. For each union it tests whether the vertices it frees contain an independent set larger than the union.

The proof of the bound uses actual integer lifts. For two products the minimum squared distance is the sum of the four local minima. Within a product changing any lift costs at least 32. The separate [saturation test](../dim32-34-e8-tournaments/#exact-distance-and-saturation-checks) covers all 4,858,169,280 vectors of squared norm 32 in $L^4$. With the final triangles, 41,541 four-root words survive the triangle test. The retained products block every individual lift. This rules out single insertions on this shell. The maximum size of a configuration in 32 dimensions remains open.
