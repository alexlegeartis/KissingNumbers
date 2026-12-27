# Two optimality results for 431,824 points

Let $L$ be the doubled E8 lattice in the [construction](README.md) and let $S$ consist of the **4,858,169,280** vectors of squared norm 32 in $L^4$. A set in $S$ is admissible if distinct points have inner product at most 16. Let $P$ be the set of 431,824 points reconstructed by [verify.py](verify.py).

1. **Sharp completion bound.** There is an explicit $A\subset P$ of size **102,624** such that any admissible subset of $S$ containing $A$ has size at most **431,824**. Thus even a complete replacement of the other **329,200** points cannot give a gain.
2. **Arbitrary small exchanges.** Any larger admissible subset of $S$ omits at least **25** points of $P$. The deletions can come from anywhere in $P$, including $A$.

Both results allow individual signed points. The new points need no symmetry, product structure or prescribed layer sizes. A larger set could still exist on this shell with a different choice of fixed points, or elsewhere on the sphere.

## Replay

Run the following commands in this directory. The first uses Python 3.10+ and NumPy. The second also builds [exchanges.cpp](exchanges.cpp) with a C++17 compiler and OpenMP. It has a substantially larger memory and time cost. Set the thread count to suit the machine.

```sh
python optimality.py --export-fixed fixed.txt
OMP_NUM_THREADS=16 python optimality.py --exchanges 24
```

The optional `--export-fixed` writes one zero-based row index per line into a new file, in the order of `d32.bin` from `verify.py --export`.

[The driver](optimality.py) rebuilds the configuration and checks all product distances in both modes. The only new data for the first proof are the indices in [anchors.txt](anchors.txt). The second proof uses the entire configuration independently of the choice of these indices. A smaller argument in 1–23 runs a shorter exchange check.

## Which points are fixed?

Keep every point of the following products.

| Products | Count | Points |
| --- | ---: | ---: |
| Axes and two heavy blocks | 4 + 90 | 24,000 |
| Four roots except the words with two copies of each of two labels | 2,449 | 39,184 |
| Selected edges on heavy rays with nonzero shift | 4,930 | 39,440 |

A heavy label has the form $x+16r$. We call $r$ the shift. Take the triples in the order of `triangles()` in [verify.py](verify.py), skip shift zero, then split each heavy factor into its pairs of opposite vectors. Within a factor take representatives $v$ with $v<-v$ lexicographically in their existing order. The resulting 40,320 eight-point products are numbered from zero. The index file selects 4,930 of them. They were found by covering unwanted words with products that block them. Verifying this subset requires no search for a cover.

## Reducing the shell

The mutually independent sign choices in each fixed product make its maximum inner product with an individual candidate a sum of local maxima. The verifier uses these maxima to make the following finite reductions.

* The axial points exclude every new point with a block of squared norm 24 or 32. The two-heavy products exclude all further points with two blocks of squared norm 16.
* In the remaining three-block case the heavy label $x+16r$ has $x\ne0$. Both root labels must have low nibble $x$. If $r=0$, the 4,930 selected products exclude every unequal pair of root labels. The test visits every choice of heavy position, empty position, heavy ray and two distinct labels over $x$.
* For four roots the verifier first tests the four projections against the selected edges. It filters the survivors against the 2,449 fixed words. A conflict with one of those words needs at least one exact root label since four contributions at most 4 sum to at most 16. This leaves **9,340** possible words. Their multiplicities of identical labels are $2+2$ for 5,990 words, $3+1$ for 3,334 and $4$ for 16. These are counts of words before choosing individual signs.

For nonzero shift, fix a position and a signed heavy lift. The two roots occupy two of the other three positions. There are 16 signed roots over $x$ at each position. A specific signed root in a specific position can occur at most twice. Indeed the common heavy block and root already contribute 24, so two completions must put opposite roots in the same remaining position. Counting the two incidences of each point gives at most $3\cdot16\cdot2/2=48$ points. Hence this entire layer, **including** the 39,440 fixed points in it, contributes at most

$$
4\cdot15\cdot7\cdot16\cdot48=322,560.
$$

## A joint bound of 46,080

It remains to count the zero-shift three-block points and all additional four-root points. We divide each point's unit weight among a small set of indices, then bound the total weight at each index.

Use a root label $a=x+16s$, also writing $a$ for a fixed representative. Choose one of the eight rays of the heavy label $x$ and orient its representative $p$ so that $p\cdot a=4$. An index consists of $a,p$ and four signs $\sigma_0,\ldots,\sigma_3$. There are $120\cdot8\cdot16$ indices.

The verifier checks these local facts for the partners $b$ occurring with repeated $a$ among the 9,340 words.

* Every partner projects nontrivially on exactly two of the eight rays, with absolute inner product 8.
* On any such ray, sign the partner to have positive projection on $p$. Its inner product with $a$ is 0 or 4. In a double pair it is 0.
* Any two partners so signed and orthogonal to $a$ have inner product at least 4.

For an occurrence of $a$ the index sign is its sign relative to the chosen representative. For any partner the sign is the sign of its projection on $p$. Fix one index and distribute weights as follows.

**Three blocks.** For a zero-shift point with heavy block $\sigma_i p$ at $i$, empty position $j$ and the two signed roots $a$ elsewhere, draw $i\to j$. Give weight $1/2$ to each of the two indices obtained by choosing the unused sign at $j$. For any fixed index there is at most one outgoing arrow per position. Two different destinations would give common contributions $16+8$.

**Double pairs.** For a word with labels $a,a,b,b$, choose either label as the repeated $a$ and either of the two rays on which the partner projects. Give weight $1/4$ to each of these four indices. Mark the unordered edge formed by the two partner positions. At most one such point can mark an edge at an index. The two identical signed roots contribute 16 and both partner contributions are positive by the local facts. The edge must have no arrow in either direction, since an arrow would give contributions $16+8$ with the double pair.

**Three equal labels.** A point with three copies of $a$ and a partner at $i$ gives weight $1/2$ at each of its two rays. Mark $i$ as a singleton. Only one point can mark this position because the three signed roots already agree and the partners have the same projection sign. The singleton must be isolated from the arrows. An outgoing arrow gives $16+8$ and an incoming arrow gives $16+4$. If there are two or more singletons, all their partners must be orthogonal to $a$. Indeed two such points have two common signed roots and both remaining contributions are nonnegative. Then no marked double-pair edge can meet any singleton. At an incident edge the two common roots give 16, one contribution vanishes and the two partners with common projection sign contribute at least 4.

**All equal.** A point with four copies of $a$ gives weight $1/8$ at each ray. At its index it excludes every arrow and singleton by the common signed roots.

The function `charge_bound()` enumerates the $4^4$ choices of outgoing arrows, allowing each position to have no arrow. For each choice it tests all subsets of isolated vertices as singletons and counts all remaining possible double-pair edges. The maximum total weight is **3**. Each point has distributed exactly one unit, giving the joint bound $120\cdot8\cdot16\cdot3=46,080$. The final sum is

$$
24,000+39,184+322,560+46,080=431,824.
$$

The original configuration attains equality.

## Arbitrary exchanges of individual points

For a point $u\in S\setminus P$ let $B(u)$ be the set of old points with inner product above 16 with $u$. An improvement with at most $k$ deletions exists exactly when some admissible set $U$ of new points satisfies

$$
\left|\bigcup_{u\in U} B(u)\right| < |U|,\qquad
\left|\bigcup_{u\in U} B(u)\right|\le k.
$$

The C++ checker visits all five norm patterns. Independent sign flips of the four blocks preserve $P$, so the first scan needs just one representative per sign orbit. For a product with sum of local maxima above 16, multiplying their multiplicities counts a subset of its blockers. The three-block scan tabulates this lower bound over the two root slots. The four-root scan sums lower bounds from the four projections onto three slots. The filters discard only candidates already exceeding the deletion budget. For every survivor the code enumerates the actual blocking lifts, stopping once their count exceeds the budget. It also recovers the 431,824 original points. At $k=24$ there are **877,588** outside sign orbits and **13,657,408** individual candidates after expansion.

Choose a smallest improving $U$. Every blocker occurs at least twice. Otherwise dropping its unique new neighbor would preserve the gain. The sets $B(u)$ are connected by overlap, since a disconnected positive gain would give a smaller improving component. Order the candidates by blocker count, unsigned ray tuple and signed tuple. A sign flip can make one member of the greatest orbit in $U$ its last signed representative. It suffices to start each search there and consider earlier candidates.

At each step branch on an old blocker currently used just once, trying all compatible ways of covering it again. If there is none used once, connectedness requires an extension sharing some current blocker. The search excludes choices tried by earlier siblings, rejects conflicts among insertions and enforces the deletion budget. All branches close without an improvement through 24 deletions.
