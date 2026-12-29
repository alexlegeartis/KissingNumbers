# A sharp completion bound for the 46D P48n construction

The [46D certificate](../../verifications/improved/dim41-46-p48-heads/data/candidate_46.npz) attains **13,387,797 points**. This is the maximum under the family inequalities below if 343 specified body classes remain occupied. The heads may have arbitrary real coordinates. The result also holds after any simultaneous invertible linear change of the ternary labels preserving the minimum table.

The 343 requirements concern pairs of a class and a squared body length. For each pair, just **one** body with a head suffices. We prescribe no head directions. The original population breaks down as follows.

| Squared body length | Required classes | Points in those classes | Other points |
| ---: | ---: | ---: | ---: |
| 18 | 1 | 1,084,590 | 0 |
| 16 | 72 | 8,323,560 | 0 |
| 14 | 270 | 2,478,600 | 743,580 |
| 12 | 0 | 0 | 717,750 |
| 10 | 0 | 0 | 39,690 |
| Pure heads | 0 | 0 | 27 |
| **Total** | **343** | **11,886,750** | **1,501,047** |

This puts a limit on rebuilding whole layers. A larger construction must leave this model, for example by using exact body products where the class estimates lose information or by dropping an entire required class at its specified length. It gives no unrestricted upper bound on the kissing number.

## Replay

From this directory run `python -B verify.py` with Python 3.10+ and NumPy. Leave assertions enabled for the [original verifier](../../verifications/improved/dim41-46-p48-heads/verify.py). The calculation uses integer arithmetic. It inherits the [body populations](../../verifications/improved/dim41-46-p48-heads/weyl43/population_note.txt) and the minimum table, with no new enumeration of the bodies.

## Admissible changes

Use the original classes and body counts at each squared length $r$. The head space has dimension six. Write $h$ for a head before normalization, $t=\|h\|^2$ and $N=r+t$. Retain the original within-family rule $N\le18$. For labels $c,d$ put $z(c,d)=\mu(c-d)/4$ using ternary subtraction. The 343 required pairs are precisely the entries with $r\ge14$ and $N=18$ in the reference list.

Allow a separate list of heads on each individual body, including an empty list. Require a copy of class $c$ to pass the family inequality against a representative $(d,s,k)$ of each required pair, including between representatives.

$$
q+h\cdot k \le \tfrac12\sqrt{N(s+\|k\|^2)},\qquad
q=(r+s-18+z(c,d))/2 .
$$

For two copies of the very same body use its actual product $r$ in place of $q$. Also require the ordinary angle test on pure heads against all points and each other. These necessary tests for the original family method are enough for the bound. We can even ignore other interactions between distinct bodies. In particular, when using separate lists the norm limit and the class inequalities remain explicit hypotheses.

## Why the required heads are forced

The central class 199 at $r=18$ must have zero head. Comparing against it gives

$$
(r+z(c,199))^2\le18(r+t)\le324.
$$

All 72 required classes at $r=16$ have $z(c,199)=2$. Their heads have squared length two. For $z(c,d)=6$ the head product is at most $-1$. Three such pairwise bounds force the sum of those three heads to vanish. The incidence matrix of the 240 triples has rank 66. The six coordinate columns of the original heads span its nullspace. Hence any realization is a linear image of the original one. The 21 coordinate products of those columns are independent, so preserving all lengths forces the map to be an isometry. The integer rank checks use reduction modulo 101 for lower bounds and explicit null vectors for the matching upper bound.

In this orientation, the 72 inequalities alone cut out a single point for each of the 270 required classes at $r=14$. The code verifies the singleton for class 4 and its orbit size. It now suffices to use the 343 reference representatives as fixed constraints.

## Counting the copies per body

The eight reflections in [verify.py](verify.py) permute the classes and the reference families while preserving $z$. The verifier checks these properties and traverses all class orbits for each $r$. Each representative is tested independently. The following table lists the orbits with positive limits. Every other orbit has limit zero.

| $r$ | Representative | Number of classes | Copies per body |
| ---: | ---: | ---: | ---: |
| 18 | 199 | 1 | 1 |
| 16 | 22 | 72 | 1 |
| 14 | 4, 5 | 270, 81 | 1 |
| 12 | 19, 64, 199 | 648, 81, 1 | 1 |
| 12 | 298 | 240 | 3 |
| 10 | 14 | 648 | 2 |
| 10 | 17 | 72 | 6 |
| 10 | 22 | 72 | 2 |
| 10 | 25 | 648 | 1 |

Let $m=\sqrt{18(r+t)}/2$. Given $24m\le b$, intersect the linear inequalities $24h\cdot k\le b-24q$ from the required families of lengths 14 and 16. Use $b=216$ initially. [polytope.py](polytope.py) enumerates the vertices exactly. The squared norm is convex, hence bounded by its largest vertex value. When $r+z(c,199)=18$ the required norm is $18-r$. In these cases the maximum is no greater, so strict convexity allows only the vertices attaining that value. The program checks these against the reference heads.

At $r=12$, class 38 first gives $t\le3$, then $24m\le198$. The resulting vertices all fail the necessary lower bound on $t$ from the central class. For class 199 the first bound $t\le9/2$ allows $24m\le207$.

For two copies on one body the angle inequality and the arithmetic-geometric mean inequality give

$$
2r \le F(h,k)=\|h\|^2+\|k\|^2-4h\cdot k .
$$

This function is convex in either argument with the other fixed. It suffices to test vertex pairs to rule out two copies. For the two cases using intervals below, take squared norms in $[a,b]$ and $[c,d]$. Bound $24m$ separately from above by rounding up at the upper endpoints. Replace $F$ by the larger expression $F+\lambda(\|h\|^2+\|k\|^2-a-c)$, still separately convex. Use $\lambda=0$ whenever either lower endpoint is zero.

### The three cases requiring extra cuts at length 10

* For class 25 use intervals with endpoints $0,3.5,4.5,5.5,6.5,7.5,8$ and $\lambda=5$.
* For class 14 let $u,v$ be the two reference heads. In the half-space $(u+v)\cdot h\le0$, split $24m$ at $192,198,204,216$. The central class gives $m\ge8$. In every interval the maximum vertex norm squared at the upper endpoint is less than $4m-28$ evaluated at the lower endpoint. This contradicts $t=2m^2/9-10\ge4m-28$. Split the surviving region by the sign of $(u-v)\cdot h$. On each side the vertex test excludes a pair.
* For class 22 let $u$ be its reference head of squared length two. On $u\cdot h\ge0$ use endpoints $0,5.5,6,6.5,7,7.5,8$ and $\lambda=5/2$. On $u\cdot h\le0$ keep only the inequalities with $q=7$. At $m=9$ the maximum squared norm is eight with unique maximizer $-2u$. This polytope is bounded, so the homogeneous inequalities at $m=7$ allow only zero. Zero gives $m<7$ and cannot satisfy them. Thus $7<m\le9$. Rescaling by $(m-7)/2$ gives $t\le2(m-7)^2$. Substituting $t=2m^2/9-10$ forces $m=9$ and $h=-2u$.

The original list attains each multiplicity, giving a total body ceiling of **13,387,770**.

## Joint changes of the pure heads and the body layers

The preceding proof singles out 504 distinct heads at $r=10$, $t=8$. They are the six forced positions for each class in the orbit of 17 and the unique negative position for each class in the orbit of 22. If one such head is absent, its class loses at least the number of bodies in that class. This is at least six even under relabeling.

Take the 27 reference poles $p$ of squared length 48. Each open cap $p\cdot y>6$ on the unit sphere has angular radius 30 degrees and contains at most one pure point. We show that a unit vector outside all caps conflicts with one of the 504 positions. The six simple reflections in the verifier permute the poles and the 504 heads. Reflect $y$ in a simple root whenever the product with that root is negative. Its product with $(1,2,4,8,16,32,64,128)$ strictly increases. The orbit is finite since the poles span the space and are permuted. We can therefore assume all six products are nonnegative.

In this chamber use just one pole inequality and the two dominant heads $H=24h$. Compatibility requires $H\cdot y\le\sqrt{18\cdot576}/2<51$. The relaxed linear inequalities give $\|y\|^2\le557/576$ at every vertex, a contradiction.

Assign each outside point to a conflicting missing head. Its product with the unit direction of that head exceeds $3/4$. The projections of any two points assigned to it onto the orthogonal five-space have strictly negative product, since $1/2-(3/4)^2<0$. There can be at most six such points. Indeed seven projections would have an affine dependence. Equating the positive and negative parts would express a squared norm as a strictly negative number. The missing body points thus pay for all pure points outside the caps. This proves the claimed total.

## Simultaneous changes of labels

Apply the [class relabeling argument](../dim41-46-class-relabeling-20261229/) to the multiplicity ceilings. On the 960 opposite pairs with $\mu=32$, the centered short-body population vector is a $-12$ eigenvector of the symmetric adjacency matrix $A$ used there. The centered coefficient vector counting copies at 10 minus forty times the copies at 16 is killed by $A(A-24I)$. The program checks both identities. Each linear isometry of the table commutes with $A$ on these pairs, so the centered contribution is zero after any such permutation. This keeps the total body ceiling unchanged even though individual populations may change.

## Exact vertex enumeration

Start with the six independent coordinates in $[-4,4]^6$ and cut one half-space at a time. Every surviving vertex is kept. Each new vertex is the intersection of the cutting plane with an edge crossing it. Two different vertices form an edge exactly when their common tight inequalities are tight at no other vertex. The common face then has only those two vertices. An edge in six coordinates requires at least five common tight inequalities, including equations defining a lower-dimensional affine hull. The code checks that the final vertices lie strictly inside the auxiliary box, so the box imposes no final restriction. All intersections use homogeneous integer coordinates with range checks before multiplication.
