# A conditional maximum in four doubled E8 blocks

Consider vectors of squared norm 32 with pairwise products at most 16. Require the fixed set below and restrict new points to $(2E_8)^4\times\mathbb R^4$, where the eight entries in each integer block have the same parity and sum to a multiple of four. **The maximum is 547,720.** Neither antipodality nor product structure is required of the added points.

## Fixed set

In [best.npz](best.npz), `R` starts with zero, followed by one representative of every line of squared norm 8 (indices 1–120, roots) and 16 (121–1200, heavy lines). `F` gives 15 orthogonal frames of eight heavy lines each. Each nonzero block label in a product takes both signs independently. `T` lists triangles, `Q` four-root products and `Y` three-root products with both signs of the tail $2u$. The line $u=e_j\pm e_i$ is indexed by `UM` in the [construction order](README.md). All indices start at zero.

Keep the following 157,048 points.

| Fixed points | Count |
|---|---:|
| Twice a root in one block | 960 |
| Two heavy vectors from one common frame in any two blocks | 23,040 |
| Poles with tail $\pm4u$ | 24 |
| Every row of `Q` | 2,971 × 16 |
| Rows of `T` indexed by `fixedT` | 5,496 × 8 |
| Rows of `Y` indexed by `fixedY` | 2,595 × 16 |

[bound.py](bound.py) enumerates the lines from the lattice definition, checks the frames, reconstructs the complete point set and writes tables for [bound.cpp](bound.cpp). See the [replay commands](README.md#coordinates-and-a-conditional-maximum).

## Possible lengths

Against twice every root, an additional block $x$ satisfies $|\langle x,r\rangle|\le8$ for every root $r$. In particular the sum of any two coordinate magnitudes is at most 4. A largest magnitude of 3 or 4 implies $\|x\|^2\le16$. For maximum at most 2 with a zero, use a root of eight signs and adjust parity at the zero, obtaining $\|x\|_1\le8$. Without a zero the all-twos case is impossible. Otherwise at most one unit sign has to be changed, so $\|x\|_1\le10$ and there are at most two twos. Squared lengths are multiples of eight, leaving only 0, 8 and 16.

The poles give $|t_i|+|t_j|\le4$ for the tail. With largest magnitude $a\le2$ its squared norm is at most 16. For $2\le a\le4$ use $a^2+3(4-a)^2\le16$. Equality requires one of the 24 tails $\pm4e_i$ or $(\pm2)^4$.

For unit vectors with nonpositive pairwise products the Gram matrix satisfies $0\preceq G\preceq2I$. Indeed $I-G$ is entrywise nonnegative and its largest eigenvalue is at most 1. Replacing a test vector by its entrywise absolute value shows the spectral radius is also at most 1. The sum of squared projections of the unit vectors onto any $d$-space is therefore at most $2d$.

For each tail of squared norm 16 the bodies have squared norm 16 and nonpositive pairwise products. This gives at most $24\cdot64=1536$ points. For attainment, use the first three frames on the axial, even-parity and odd-parity tails, respectively. Put a signed member of the chosen frame in any one block.

## Continuous tails of squared norm 8

For an unsigned body tuple, `score` sums the absolute values of its four block products with a fixed tuple. Independent signs in each fixed product attain the sum against any signing of the candidate. A fixed triple with body score $z$ imposes
$$
z+2|\langle t,u\rangle|\le16.
$$
The tables check divisibility of $z$ by four for the relevant blocks. A score above 16 excludes the tuple. Otherwise these constraints and the poles give twelve slabs with widths $|\langle t,u\rangle|\le b_u$ where $b_u\in\{0,2,4\}$.

If their bounded intersection meets the required sphere, some vertex has squared length at least 8 by convexity. At each vertex four independent equations are active, even in lower dimension. The routine `patterns` enumerates every choice of four rows and right sides in $\{-4,-2,0,2,4\}^4$ by integer adjugates and verifies each solution by substitution. After the pole and length checks there are 288 vertices to consider. Of the vectors $p_u=\lceil|\langle t,u\rangle|/2\rceil$ only 72 are coordinatewise minimal. If all 72 violate some $z+4p_u\le16$, no real tail works.

## Counting the remaining cases

* **Two heavy lines, or a heavy line and a root.** The matched frames alone rule out all $1080^2$ heavy pairs outside the fixed set. Of the 92,160 placements of a heavy line and a root passing this test, none survives the remaining checks with a real tail.
* **Triangles.** Fix the heavy block and line. For 120 lines the frames allow no roots. For 960 lines they allow eight root lines in each other block. Now fix the heavy sign. For each of $3\cdot16$ signed roots, two distinct completions already share product 24, so their remaining roots must be opposite in the same position. This permits at most two completions per signed root. Counting each point twice gives 48 per heavy sign, or 96 per line and position. This bound is attained in 3,336 cases. In every other case all existing products, 4,096 in total, are fixed. Every candidate in those cases conflicts with a fixed product. The total is bounded by $3336\cdot96+4096\cdot8=353024$.
* **Three roots.** Test each of $4\cdot120^3$ triples against the fixed products, initially ignoring the tail. A triangle conflict needs the same three occupied positions and at least one identical root line, since otherwise the score is at most $8+4+4$. There are 2,127,674 surviving body projections. Each triple occupies exactly one complete pair of positions $(0,2)$ or $(1,3)$. Use that pair and its two root lines as a key. The 7,600 triples in `Y` use 1,900 keys four times each. Every surviving body with any other key fails the continuous tail test.
* **Capacity of a key.** Fix also both signs in the key. Their contribution is 16. The residuals have squared norm 16, pairwise products at most zero and half their squared norm in four tail coordinates. The projection inequality gives $m/2\le8$. Summing over signs and keys gives $1900\cdot4\cdot16=121600$.
* **Four roots.** A triple rejected by a body score above 16 excludes every completion since the fourth term can only increase the score. Checking the remaining tuples against `Q` and fixed `Y` rules out any further four-root point among all $120^4$ unsigned possibilities.

The sum is $24000+24+1536+353024+47536+121600=547720$. The [construction](README.md) attains it. This argument gives no unrestricted upper bound on the kissing number.
