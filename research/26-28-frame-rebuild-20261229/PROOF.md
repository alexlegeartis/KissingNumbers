# Sharp limits for square replacements in the large layers

Scale every point to squared norm 128, with maximum inner product 64
between distinct points. The bounds below apply to the specified square
replacements. The unrestricted kissing numbers remain open.

## One square

Split the first 24 coordinates into the octad $I$ and its complement $J$
as in [geometry.py](geometry.py). Exactly 69,120 points of the Leech shell
have squared norm 64 in each block. They split into 135 frames of 512
points. In frame $f$ we can independently choose one of 16 signed axis
vectors of length 8 in $I$ and one of 32 signed axis vectors of length 8
in $J$. Write $W(f)$ for the second set. A **site** is a particular vector
$\beta\in W(f)$. There are 4,320 sites.

At one site choose vectors $u,v$ on two distinct, orthogonal first-block
axes. Remove the four points with first components $\pm u,\pm v$ and
insert the eight points

$$
(\pm (u+v)/2,\ \beta,\ \pm t),\qquad
(\pm (u-v)/2,\ \beta,\ \pm t').
$$

Both signs in each expression are independent. The orthogonal tails
$t,t'$ have squared norm 32. They lie in a fixed two-dimensional plane
common to the family, with a rotation angle that may vary from site to
site. Each square gains four points. We allow at most one square per
site in each family and require all inserted points to be distinct.

## Binary geometry

[geometry.py](geometry.py) specifies the basis and the label map. The
eight-dimensional vector space over $\mathbb F_2$ carries a quadratic
form $Q$ with nondegenerate polar form $B$. Adding labels amounts to
bitwise XOR. The script verifies the following properties from integer
coordinates.

* The frame labels $f$ are all nonzero vectors with $Q(f)=0$. Lines of
  first-block components of new points have labels $p$ with $Q(p)=1$.
  The representative $V(p)$ has squared norm 32. For distinct lines
  the absolute inner product is $16B(p,q)$.
* The two lines of a square have labels $p$ and $p+f$. For each $f$ the
  28 unordered pairs of original axes correspond bijectively to the
  28 such unordered pairs of labels.
* For $f\ne g$ and each $\beta\in W(f)$ the maximum inner product with
  $W(g)$ is $32-16B(f,g)$. Distinct sites within a single $W(f)$ have
  nonpositive inner product.

Choose distinct nonzero $h,k$ with $Q(h)=Q(k)=B(h,k)=0$. We require
all 32 sites of each of the 32 frames with labels in

$$
D(h,k)=\{f\ne 0: Q(f)=0,\ B(f,h)=0,\ B(f,k)=1\}.
$$

Other sites are allowed. The original axes, the matching of first-block
lines to tails and the angle are all free choices at each site.

**Claim.** For every pair $h,k$ checked by [planes.py](planes.py), exactly
64 assignments of unordered axis pairs on the required sites are possible.
All 32 sites of a frame must use the same pair. Additional sites can occur
only in $W(k)$ and $W(h+k)$. The claim counts discrete assignments and
leaves the number of angular parameters open.

## Cliques of eight sites

Call two sites adjacent when their inner product in $J$ is 32. Given
squares at adjacent sites, one of the two matchings between their pairs
of tail lines pairs lines at angles of at most 45°. Thus the corresponding
tails have absolute inner product at least $32/\sqrt 2$. With independent
signs the first-block contribution must be less than 16 in absolute
value. The matched first-block lines must therefore be orthogonal.

Consider eight pairwise adjacent sites with labels $f_i$ forming an affine
hyperplane of a totally singular four-dimensional subspace $U$, so $Q$
vanishes on $U$. The checker verifies these hypotheses at every
identification of sites. At each site choose either first-block label
$p_i$. The other label is $p_i+f_i$. The orthogonal matching together
with $B(f_i,f_j)=0$ gives

$$
B(p_i,f_j)=B(f_i,p_j).
$$

Consequently $A(f_i,f_j)=B(p_i,f_j)$ extends to an alternating bilinear
form on $U$. Indeed the displayed symmetry takes every linear relation
among the $f_i$ to the same relation among the functionals $B(p_i,\cdot)$
on their span $U$. The diagonal vanishes because
$Q(p_i)=Q(p_i+f_i)=1$ and $Q(f_i)=0$. No row vanishes, since that would
put $p_i$ in $U^\perp=U$, contradicting $Q(p_i)=1$. Thus $A$ has rank
two or four.

**No first-block line can occur twice in an eight-clique.** If the line
with label $p$ occurred at two sites, its tails would have to be
orthogonal, since blocks $I$ and $J$ already contribute $32+32$.
As $p\notin U$, a third site $j$ satisfies $B(p,f_j)=1$. One of its two
first-block lines has absolute inner product 16 with the repeated line.
Its tail has absolute inner product at least $32/\sqrt 2$ with at least
one of the two orthogonal tails, violating the bound. This argument only
needs an eight-clique. Its eight distinct pairwise orthogonal singular
labels span a totally singular space of dimension four. Such a space has
dimension at most four by nondegeneracy, and dimension three would allow
only seven nonzero labels.

### Seven common neighbors determine the pair at the eighth site

Suppose two sites with the same label $f$ complete the same seven sites
to cliques as above. Write $p,p'$ for one first-block label from each
completion. The seven other labels $f_j$ span $U$, since a linear
hyperplane in $U$ meets the affine hyperplane avoiding zero in at most
four points. Both completions therefore give the same form $A$, and
$\Delta=p+p'$ belongs to $U^\perp=U$.

**Rank four.** On the seven labels the functional $A(\Delta,\cdot)$ can
be nonzero only where $A(f,\cdot)$ is nonzero. When $A(f,f_j)=0$,
the orthogonal matching implies that both lines of one pair are
orthogonal to both lines of the other. Thus $B(\Delta,p_j)=0$.
At $f$ we also have $A(\Delta,f)=B(p,\Delta)=0$ by
$Q(p)=Q(p')=1$ and $Q(\Delta)=0$.

On the affine hyperplane, $A(f,\cdot)$ takes the value one exactly
four times, since it is nonzero and vanishes at $f$. Every nonzero
functional takes the value one at least four times there. Hence
$A(\Delta,\cdot)$ is zero or equals $A(f,\cdot)$ on the spanning
set. Nondegeneracy gives $\Delta=0$ or $\Delta=f$.

**Rank two.** The radical has dimension two and misses the affine
hyperplane because none of the eight rows vanishes. The hyperplane is
the union of two cosets of the radical, each with four labels. In either
coset the eight lines of its four squares give the same functional
$B(p_i,\cdot)$ on $U$. Exactly eight labels with $Q=1$ give this
nonzero functional. Indeed all extensions form a coset of $U$, and
$Q$ varies on it by the given functional. Repetition is impossible.
The three already chosen pairs leave precisely two labels.

In both cases the unordered pair at the remaining site is unique.

## Finite verification

[rigidity.py](rigidity.py) builds the adjacency graph on the 1,024
required sites. Seven pairwise adjacent common neighbors give the
identification proved above. Taking the transitive closure gives 128
parts of eight sites each. Between parts we retain only edges witnessed
by an eight-clique, giving 2,368 edges.

Each part has 28 choices. An edge requires four distinct labels and at
least one orthogonal matching. The search branches on an unassigned
variable with the fewest remaining choices and prunes a branch whenever
an unassigned variable has none. It finds exactly 64 solutions. In each
solution the four parts with any given label $f$ choose a common pair.

A single orthogonal basis in the tail plane suffices to realize each
solution. Assign the label $p$ with $B(p,k)=0$ to the first tail line.
In each of the two resulting columns the labels are distinct and their
pairwise $B$ values never exceed those of the corresponding frame labels.
This ensures the bound of 64 within the family.

At each possible additional site of frame $f$, test all 28 pairs. Every
required frame $g$ with $B(f,g)=0$ contains at least one adjacent site.
Here we require an orthogonal matching and allow repetitions across the
unmatched lines. For each of the 64 solutions only the extra frame labels
$k$ and $h+k$ survive.

## Several planes

[planes.py](planes.py) uses the planes from [assemble.py](assemble.py).
There is one family in 26D, three in 27D and six in 28D. Each has the
1,024 required sites described above. Additional squares use the same
planes. If two families occupy a common site $\beta$, their tail planes
must be orthogonal. Indeed $\beta$ already contributes 64 and both signs
of every first-block component and every tail are available independently.
A single site therefore admits at most $\lfloor d/2\rfloor$ squares in
tail dimension $d$.

The union of the possible additional frame labels has size two in 26D
and three in 27D and 28D. Each frame has 32 sites. Multiplying by the
maximum number of squares per site gives the following sharp limits for
square replacements alone.

| Dimension | Required squares | Maximum extra squares | Total squares | Points at 196,560 plus four per square |
|---:|---:|---:|---:|---:|
| 26 | 1,024 | 64 | 1,088 | 200,912 |
| 27 | 3,072 | 96 | 3,168 | 209,232 |
| 28 | 6,144 | 192 | 6,336 | 221,904 |

Squares at the same $\beta$ use disjoint sets of original axes, since
their first-block components must also be orthogonal. Thus the removals
in the table are disjoint. The files [core26.npz](core26.npz),
[core27.npz](core27.npz) and [core28.npz](core28.npz) attain the bounds.
The full configurations use other types of points as well, so they may
use fewer squares.
