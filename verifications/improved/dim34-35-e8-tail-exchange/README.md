# A new layer in 34 dimensions and a rebuilt 35-dimensional code

In 34D we give up two poles and put 128 points in their place. We can turn their final two coordinates independently through 30° arcs. With the rest of the code fixed, **128 is the exact maximum** for replacements supported on one eight-dimensional block and the tail plane, even with arbitrary real coordinates. Both kissing numbers below are lower bounds.

| Dimension | [Previous here](../dim33-35-e8-joint-exchanges/) | [LoopOPT](https://github.com/YUYING07/LoopOPT/blob/2b988c1d7127a49767b2a64466d7b45f3e04d2b1/assets/kissing-numbers/comparison.md) | Here | Gain here | Gain over Yu |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 34 | 457,070 | 456,534 | **457,340** | +270 | +806 |
| 35 | 486,836 | 482,204 | **486,980** | +144 | +4,776 |

## Reproduce the two codes

Run these commands in this directory. Python 3.10+ and NumPy suffice for the proof. The optional C++17 check reads only the exported coordinates. Use a fresh directory for the export. OpenMP is optional.

```sh
python verify.py
python compare.py
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
export OMP_NUM_THREADS=8
./check_pairs 34 457340 points/d34.bin
./check_pairs 35 486980 points/d35.bin
```

[verify.py](verify.py) reconstructs the Cartesian products, checks the [counts](claims.json) and checks the SHA-256 digests on export. Within one product, two distinct points differ by squared distance at least 32 in some factor. Between products we add the four minimum squared block distances and the squared distance between tails. For the new 34D layer we bound the dot products directly.

**Both files have 35 signed bytes per row** with no header. The first 32 are ordinary Euclidean coordinates, the body of the point. In 34D, interpret the last three bytes $(a,b,c)$ as the planar tail $(\sqrt8 a+\sqrt2 b+4c,\sqrt6 b)$. In 35D use $(a,b,c)$ directly. Every squared norm is 32. Divide by $\sqrt{32}$ for unit length. [check_pairs.cpp](check_pairs.cpp) compares $r+s\sqrt2$ to 16 by checking signs and squaring integers. The maximum dot product between distinct points is 16 in each code.

| Dimension | Pairs checked | Pairs at 60° | Antipodal pairs |
| ---: | ---: | ---: | ---: |
| 34 | 104,579,709,130 | 719,131,210 | 228,670 |
| 35 | 118,574,516,710 | 744,032,664 | 243,490 |

## How the exchange works

[d34.txt](d34.txt) and [d35.txt](d35.txt) list the selected words. Each row has four hexadecimal bytes in the [block alphabet](../dim32-34-four-e8-blocks/). The first group lists four-root words. Each group after a blank line lists triples for one [tail line](../dim33-35-e8-packets/) in order. A zero byte marks the missing root. We use the [same triangle selection](../dim33-35-e8-flexible-triangles/#how-to-reconstruct-the-points) in both dimensions.

The 35D short tails lie on six lines in three perpendicular pairs. Choose one line per pair. All three representatives have squared norm 8 and absolute pairwise product 4. We can assign their triples to the three lines in a plane with representatives

$$u_1=(\sqrt8,0),\qquad u_2=(\sqrt2,\sqrt6),\qquad u_3=(\sqrt2,-\sqrt6).$$

Each triple takes both tail signs. Thus the largest pairwise tail product between two groups is unchanged. This gives eight starting selections from the earlier 35D code. The best 34D result descended from lines 1, 3 and 4, numbered from zero. We refitted the four-root words and triples together, including the cost in lost triangle edges. For 35D we took a different selection, lines 0, 3 and 4, refitted it in the plane and restored compatible triples on the three omitted lines. We then optimized all six lines and the four-root words together. The word lists certify the outcomes independently of this search.

| Dimension | Four roots | Triples by line | Missing equal edges | Missing distinct edges | Poles | Longer tails |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 34 | 3,140 | 512, 688, 684 | 39 | 18 | 4 | 128 |
| 35 | 3,060 | 511, 512, 694, 694, 694, 694 | 21 | 34 | 12 | 384 |

The axial points, paired heavy blocks and complete triangles give 377,280 points. Add 16 points for each word, subtract eight for each missing edge and add the last two columns. In 34D we lose 38 words and recover 94 edges for a gain of $94\cdot8-38\cdot16=144$. The new layer adds another $128-2=126$. In 35D we gain eight words and recover two edges. [compare.py](compare.py) measures the changes in the same coordinate basis.

| Dimension | Points retained | Removed | Inserted |
| ---: | ---: | ---: | ---: |
| 34 | 207,900 | 249,170 | 249,440 |
| 35 | 452,756 | 34,080 | 34,224 |

## The 128 points and their angular freedom

In the first through fourth blocks use heavy labels `50`, `90`, `50`, `90` respectively. Each gives the 16 signed vectors of an orthogonal frame of length 4. Place one vector in its block, put zeroes in the other blocks and append either $(4,0)$ or $(-4,0)$. Drop the poles $\pm 2u_1$. The first line uses only triples whose roots have absolute product at most 4 with the frame vectors in the same block.

Each of the 128 tails can rotate by up to 15° in either direction. A first-line triple contributes at most $4+8\sqrt2<16$ to the product. The other short lines are at least 45° away, so their triples contribute at most $8+8=16$ and their poles at most 16. The zero-tail comparisons are unchanged. Different bodies in the new layer have nonpositive product. For identical bodies the two tails stay at least 150° apart. Choosing the same rotation for each antipodal pair gives **64 independent angles** while preserving antipodality. The export uses zero rotations.

## Why 128 is sharp for one-block replacements in 34D

Keep the other 457,212 points fixed. Allow any packing of additional points of squared norm 32 with arbitrary planar tails and with each body supported in at most one block. The choice of block can vary from point to point. We show that each of four blocks admits at most 16 points for each sign of the horizontal tail coordinate.

**The body has length at most 4.** Write the body in its block as $v$, of length $r$. By permutations and even sign changes put $v_1\ge\cdots\ge v_7\ge|v_8|$ in the original coordinates. The axial points include $(4,4,0,\ldots,0)$ and $(2,\ldots,2)$ and are invariant under these symmetries. Thus $v_1+v_2\le4$ and $\sum v_i\le8$. The ordered cone has eight independent rays, given by a prefix of one through six ones followed by zeroes, and by seven ones followed by $\pm1$. A nonzero vertex of the truncated cone lies on a ray or on two rays with both inequalities tight, since at most two ray coefficients can be positive at a vertex. The function `axial_bound` checks all 20 nonzero vertices over the rationals. The largest squared norm is 16. Convexity gives the bound throughout the polytope.

**The tail lies in one of two arcs.** Put $x,y$ equal to the absolute horizontal and vertical tail coordinates. The four poles give $x+\sqrt3 y\le4\sqrt2$. Since the tail length is at least 4, its direction is within 15° of the positive or negative horizontal axis. Indeed in the first quadrant the pole at 60° requires an angular difference of at least 45°. Set $D=4\sqrt2-x$. Then

$$0\le D\le4\sqrt2-4\cos(15^\circ)=\sqrt2(3-\sqrt3),\qquad r^2=8\sqrt2 D-D^2-y^2\ge D(8\sqrt2-4D/3).$$

**Each nonzero body points close to a frame vector.** Express the body in the orthonormal basis obtained by dividing the chosen frame vectors by 4. The first-line roots projecting to this block give at least 126 different sign vectors of a common parity, closed under negation. The function `check_frame` verifies this directly. Each occurs with both tail signs. For $r>0$ the maximum product $M$ of the unit body with these signs satisfies

$$M\le\frac{16-\sqrt8 x}{r}=\frac{\sqrt8 D}{r}\le 3-\sqrt3.$$

Let $a_1\ge\cdots\ge a_8$ be the sorted absolute coordinates of the unit body. We can match its signs except possibly at the two smallest entries. If parity agrees and the desired sign vector is absent, flip both. If parity disagrees, one of the two single flips is present because at most one antipodal pair is missing. Therefore

$$M\ge a_1+\cdots+a_6-a_7-a_8\ge a_1+\sqrt{1-a_1^2}.$$

For the last inequality decompose $(a_2,\ldots,a_8)$ into nonnegative multiples of vectors with an initial string of ones. On a prefix of length $j$ the linear form with five plus signs and two minus signs has value $j$ for $j\le5$, then 4 and 3. Each value is at least $\sqrt j$, so the triangle inequality suffices. The concave function $a+\sqrt{1-a^2}$ exceeds $3-\sqrt3$ at both ends of $[1/\sqrt8,9/10]$. Hence $a_1>9/10$.

**At most one point fits each choice of block, signed frame vector and arc.** Assign the body to its nearest signed frame vector, assigning a zero body arbitrarily. Two unit bodies assigned to the same vector have product at least $2(9/10)^2-1=31/50$. Tails in the same arc differ by at most 30°. The product of two points with the same choices is at least

$$\frac{31}{50}rs+\frac{\sqrt3}{2}\sqrt{32-r^2}\sqrt{32-s^2},\qquad 0\le r,s\le4.$$

This bound also holds when one body vanishes. It is concave in each argument separately and exceeds 16 at all four corners. Thus there are at most $4\cdot16\cdot2=128$ replacements. The construction attains the bound.

For the exported configuration there is also no room to insert a point with tail length at least 4, even with a body spanning several blocks. In that case the same pole argument gives $x\ge4\cos(15^\circ)>3.8$. The 128 points require $x+|v_i|\le4$ for each of the 32 body coordinates in the frame bases. Then $x\le4$, $y<1.1$ and $|v_i|<0.2$, contradicting squared norm 32.

## A separate sharp limit in 35D

Keep all 12 poles. Among other points, at most **384** can have tail length at least 4, with no restriction on the body. For sorted absolute tail entries $x\ge y\ge z$, the poles impose $x+y\le4$. If $x\le2$ the squared length is at most 12. On $2\le x\le4$ the upper bound $x^2+2(4-x)^2$ is convex and reaches 16 only at $x=4$. Thus the only possible tails are the six signed coordinate vectors of length 4.

For each tail, the bodies have length 4 and pairwise nonpositive products. Their unit Gram matrix $G$ of order $m$ has rank at most 32. Since $t^2\le-t$ on $[-1,0]$ and the sum of all entries is nonnegative, $\mathrm{tr}(G^2)\le2m$. Cauchy–Schwarz gives $m^2\le32\,\mathrm{tr}(G^2)$, hence $m\le64$. Our 35D construction uses all $6\cdot64$ places with label `10` in each block. These two limits concern the specified layers only.
