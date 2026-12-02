# Negative results and search gates for kissing lower bounds
30 November 2026. These are scoped exclusions, not upper bounds on kissing numbers. Separate exact exclusions from runs that merely found no witness. No record table is changed.

## Exact exclusions

### 26D: changing pure transverse heads while keeping axial body directions

Against [Takhanov v0.2](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2), the old four axial banks include 16 body directions with four copies and 64 with two (the perpendicular axial banks overlap on 16, not 48). With six pure heads the head plane is a regular hexagon. Each other point has transverse norm at most `1/sqrt(3)` in unit normalization. For two points on the same oriented body ray, the body dot is then at least 2/3; they need a transverse dot at most -1/6, so the normalized transverse directions meet at angles of at least 120 degrees. At most three copies per body ray remain, costing at least 16 old axial points for two new heads.

For five pure heads with largest cyclic gap no greater than `g=acos(-1/16)` (~93.58 degrees), the same loss of at least 16 applies. Indeed the transverse norms are at most `R=sqrt(8/15)`. For a pair on one body ray the full dot is `sqrt(1-a²)sqrt(1-b²)+ab cos(theta)`; its minimum on `[0,R]²` is at a corner by separate concavity. Thus every allowed pair of transverse directions is at least `pi-g` apart. If four copies exist, each of the four has an adjacent one within angle g. If its transverse norm were at most `sqrt(2/5)`, the corner bound for that pair would give a dot of at least `sqrt(7)/5-1/(20 sqrt(3)) > 1/2`, impossible. Hence all four directions must occupy head gaps wider than `acos(1/4)>75 degrees`. There are at most three such gaps because the fifth gap is at least 60 degrees, and no such gap can hold two of these directions: their eligible angular interval has length at most `g-acos(1/4)<pi-g`. This excludes the five-head replacement within that gap cap on the fixed body stock, not large-gap heads or new body directions. The [algebraic 26D tie](https://github.com/alexlegeartis/KissingNumbers/commit/e74d35257e390dca99bf97e9dba4f171a3980257) is separate.

### 26D: swapping whole midpoint components does not unlock the central ten-flat

Start from [Takhanov v0.2's compact 201,212 witness](https://github.com/k-nic/KissingNumbers/blob/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d26_certificate.npz), not from the earlier 201,180/201,204 stocks. Its 8,832 midpoint rows have 4,416 distinct 24D bodies, each with two opposite tails on one of the two diagonal axes. Keep the bodies and the two tail axes fixed but allow either axis at every body. Two bodies with dot above 32 must be assigned opposite axes (and the original assignment witnesses that these dots are at most 64). Conversely different axes contribute zero for all four pairs; dots at most 32 allow either assignment. The resulting bipartite graph has 18 connected components, of sizes 4,096, 256 and sixteen copies of 4. An assignment differs from the original by independent whole-component swaps.

The 17 smaller components can be flipped independently while keeping all other rows, including all 104 rational rows; their bodies do not move so equatorial clearance is unchanged. The largest component cannot flip with the rational rows fixed: every one of the 104 rational rows has a conflict with it after the swap. Thus the smaller swaps yield 2^17 distinct embedded equal-count witnesses (no claim of nonisometry), with up to 640 actual rows replaced, but they **cannot change the compatibility of any test point in the central ten-flat**. That flat uses the eight coordinates `0,2,4,5,6,10,11,23` (zero-based) and the two tail coordinates. In each smaller component, the sets of projected bodies on the eight coordinates agree between the two tail axes; therefore the entire set of projected midpoint rows on the ten-flat is unchanged by every such flip. The statement does not exclude rephasing by continuous angles, removing rational rows to flip the largest component, donors off the ten-flat, or changing midpoint bodies.

```python
# python replay_26.py path/to/d26_certificate.npz
import collections, hashlib, pathlib, sys
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
path = pathlib.Path(sys.argv[1])
assert hashlib.sha256(path.read_bytes()).hexdigest() == "35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec"
A = np.load(path)
B = A["added_integer"].astype("int64")
M = A["midpoint_rows"]
Q, den = A["fraction_numerators"], A["fraction_denominators"]
U, ix = np.unique(B[M,:24], axis=0, return_inverse=True)
assert len(U) == 4416 and np.all(np.bincount(ix) == 2)
T = B[M,24:]
axis = np.empty(len(U), dtype=int)
for k in range(len(U)):
    a,b = T[ix == k]
    assert np.array_equal(a,-b) and np.all(abs(a) == 4)
    axis[k] = int(a[0]*a[1] < 0)
# Binary32 dot products are exact: every partial sum has absolute value <= 24*8*8.
assert abs(U).max() <= 8
F = U.astype("float32")
G = F@F.T
P = G > 32
np.fill_diagonal(P,False)
assert G[P].max() <= 64 and not np.any(P & (axis[:,None] == axis))
n,C = connected_components(csr_matrix(P), directed=False)
sizes = np.bincount(C)
assert collections.Counter(sizes) == {4096:1,256:1,4:16}
N = B[np.setdiff1d(np.arange(len(B)),M)]
V = np.c_[np.full(len(U),4),8*axis-4] # one of the two opposite new tails
DN = U @ N[:,:24].T + abs(V @ N[:,24:].T)
DQ = U @ Q[:,:24].T + abs(V @ Q[:,24:].T)
I = [0,2,4,5,6,10,11,23]
for k in range(n):
    ix = C == k
    assert np.all(DN[ix] <= 64)
    if sizes[k] == 4096:
        assert np.all(np.any(DQ[ix] > 64*den,axis=0))
    else:
        assert np.all(DQ[ix] <= 64*den)
        assert set(map(tuple,U[ix & (axis == 0)][:,I])) == set(map(tuple,U[ix & (axis == 1)][:,I]))
assert 2*sum(sizes[sizes<4096]) == 640
```

### 27D: do not enumerate the complete signed-pentad / two-tetrahedra replacement

The obvious complete carrier has 1,360,128 bodies. In each Golay octad, keep five of the slots with fixed signs and average the four legal sign patterns on the other three slots. In raw Leech squared norm 128, every body is a signed pentad of fours, with squared norm 80. The four parent Leech vectors have pairwise dot 64. By averaging, every other Leech vector has dot at most 64 with the body, so the four parent vertices are precisely the equatorial blockers. The count is 759 * 56 * 32; each pentad lies in a unique octad. Append all four tails from either parity tetrahedron of (±4,±4,±4). These have norm squared 48 and mutual dot -16 inside each tetrahedron, so each four-point packet is valid.

For packets of the **same tail parity in the same fixed orientation**, equal tails contribute 48, so the two bodies must have dot at most 16. On normalizing the signed pentads, their off-diagonal dots lie in `{-5,-4,-3,-2,-1,0,1}/5`. The degree-four spherical Delsarte polynomial in dimension 24 below has nonnegative normalized Gegenbauer coefficients and is nonpositive on these seven values. Since the Gegenbauer kernels are positive semidefinite, it bounds each parity class by floor(29952/49)=611 packets. Thus even keeping all 196,560 Leech points for free, this complete two-orientation carrier gives at most 201,448, far below [210,108](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). No need to enumerate this carrier if it is the sole replacement. This does not rule out mixtures with other types of bodies, incomplete packets or independently rotated tetrahedra.

```python
from fractions import Fraction as Q
coeff = [Q(1), Q(24), Q(18239,343), Q(13800,49), Q(86250,343)]
assert sum(coeff) == Q(29952,49) and all(c >= 0 for c in coeff)
for j in range(-5,2):
    t = Q(j,5)
    g = [Q(1), t]
    for k in range(1,4):
        g.append(((24+2*k-2)*t*g[-1]-k*g[-2])/(24+k-2))
    assert sum(c*p for c,p in zip(coeff,g)) <= 0
assert 196560 + 2*611*4 == 201448 < 210108
```

### 35D: weighted binary banks cannot pin 31 coordinates at the sparse-safe cap

Take a single affine binary layer of size at least `2^18`, with weights summing to one, each at most `1/32`, and every nonzero difference of weighted size at least one quarter. Every Hamming-weight-eight difference forces all eight coordinates to weight exactly `1/32`. If the union of these coordinates reaches 31, the scheme fails: retain 31 pinned coordinates and any positive residual coordinate. A vector with exactly seven pinned ones must use the entire residual mass and hence the retained coordinate; every vector has at least seven pinned ones. Thus the projection is injective and gives a binary linear code of length 32, dimension at least 18 and distance 8, ruled out by [Grassl's bound 7](https://www.codetables.de/BKLC/BKLC.php?k=18&n=32&q=2). With 32 pinned coordinates retain them and drop all zero weights. Independently, three coordinates of combined weight strictly less than `1/32` could be deleted to get the same contradiction. This test does not apply to nonlinear banks or interfaces allowing weights above the cap.

### 40D: one signed Smart octad cannot fund a full Walsh replacement

Pin [B. Smart's 4,267 supports](https://aeb.win.tue.nl/codes/cwc/d8/a40.8.8.4267H) by SHA-256 `0566ebf4da8b4997c9a782ea537ba3f35125d9c53201fa0cd94551a803ac47e2`. Fix any supported even sign row `v` on one octad `B`. The candidate bank has up to 64 norm-squared-16 rows: keep `v` on `B`, and on the 32 outside positions put one half of a fixed sign phase times a selected affine Walsh character, with arbitrary bijective labels in GF(2)^5. Remove `v`; since its dot with every candidate is 8 > sqrt(8*16)/2, this one removal is mandatory.

For each Smart octad `W` meeting `B` in four positions, form the four-incidence vector `W minus B`. If the parity on its four outside signs matches the old even row with the inherited signs on the intersection, it forces that specific old row out (dot 6 > sqrt(8*16)/2). Thus a quartet with no forced removal obeys one affine parity equation for *all* retained character frequencies. If those frequencies have affine dimension `k`, the surviving no-loss incidences annihilate `k` independent linear label functions as well as the all-one vector. Their rank is at most `31-k`, irrespective of label bijection, octad signs and phase.

The exact binary replay below covers **all 4,267 owners**. Their incidence ranks have histogram {28: 58, 29: 142, 30: 253, 31: 3814}. Disjoint independent blocks force at least 14 distinct charged octads at frequency dimension 5, and at least 6 at dimension 4. A charged nonconstant quartet in the full bank has exactly eight incompatible old signed rows: its four distinct labels are affinely independent and each of the 16 sign patterns occurs four times. For a full affine frequency flat of dimension 4, a nonconstant quartet has at least three distinct projected labels (each label has multiplicity at most two, and two paired labels give constant parity). Thus it gives at least four wrong old patterns out of at least eight possible ones. A constant parity matching the old even row can only increase the loss.

Consequently, the 64-row full bank costs at least 112 sparse rows, in addition to `v`; a 32-row affine frequency flat costs at least 24, besides `v`; flats of smaller dimension have at most 16 new rows. Even granting the existing independent +39 central split free of cross-conflicts, none beats Carder's 1,139,175. With *no* central split, an arbitrary subbank also cannot win: at most 56 rows misses the needed +56 even before the quartet losses; above 56 at least one nonconstant quartet is forced and at least ceil((m-32)/4) of its old rows must go for `m` retained candidates. Then `m-1-ceil((m-32)/4) <= 55`. This does not exclude arbitrary non-full subbanks combined with the central split, multiple owner octads, different tail families, or simultaneous alterations of the other layers. It is not an upper bound on the 40-dimensional kissing number.

**The standalone exclusion is stronger than Walsh.** Allow an arbitrary collection of distinct outside sign patterns with the same half amplitudes, not necessarily characters. The nonpositive mutual tail dots give the orthoplex bound `m <= 64` in dimension 32. The affine span of `m` binary sign patterns has dimension at least ceil(log2 m); a quartet with no loss annihilates its linear direction space. For `m <= 16` the gain is at most 15. For `17 <= m <= 32` the no-loss rank is at most 27, so the six charged octads give net gain at most `m-1-6 <= 25`. For `33 <= m <= 64` the rank is at most 26, so the 14 charged octads give net gain at most `m-1-14 <= 49`. This excludes every standalone equal-amplitude sign bank on one owner even if the tails are not a Walsh system, giving at most 1,139,169 points in that specific class. Unequal tail amplitudes do not satisfy this sign-parity argument.

```python
# python replay.py a40.8.8.4267H
import collections, hashlib, pathlib, sys
raw = pathlib.Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest() == "0566ebf4da8b4997c9a782ea537ba3f35125d9c53201fa0cd94551a803ac47e2"
rows = [int(s, 16) for s in raw.decode().splitlines()[1:]]
assert len(set(rows)) == len(rows) == 4267 and all(x.bit_count() == 8 for x in rows)
hist = collections.Counter()
for B in rows:
    pool = []
    for W in rows:
        if W == B:
            continue
        r = (B & W).bit_count()
        assert r <= 4
        if r == 4:
            pool.append(W & ~B)
    charge5 = charge4 = 0
    for i in range(10):
        piv, rest = {}, []
        for row in pool:
            x = row
            while x and x.bit_length() in piv:
                x ^= piv[x.bit_length()]
            if x:
                piv[x.bit_length()] = x
            else:
                rest.append(row)
        r = len(piv)
        if i == 0:
            hist[r] += 1
        charge5 += max(0, r-26)
        charge4 += max(0, r-27)
        if r <= 26:
            break
        pool = rest
    assert charge5 >= 14 and charge4 >= 6
assert hist == {28:58, 29:142, 30:253, 31:3814}
```

### 27D: regular tetrahedra over scaled Leech contact midpoints

Keep all 12 original `(±8,±8,0)` tail poles (all permutations, raw norm squared 128). Let `b=(u+v)/2` be the midpoint of any pair of Leech roots with `u·v=64`, so `||b||²=96`. Try replacing ordinary roots with full four-point packets having body `a b` and a regular tetrahedron of tails at that body (`a>=0`). This is a *different* owner family from the prior BW-root tetrahedra or the fixed signed-pentad tests.

For a packet to be legal internally its body has squared norm at most 80, hence its tail radius is at least sqrt(48). At exactly sqrt(48), scale tails by four. A pole-legal vector has squared norm 3 and all pairwise sums of coordinate magnitudes at most 2. If it is not a cube corner, its largest magnitude is at least 5/3 and the other two at most 1/3 (use `a²+2(2-a)²>=3`). Two such axial vertices with the same dominant axis cannot have product -1; hence a tetrahedron has a cube corner. An axial vertex has product -1 with a cube corner only at magnitudes (5/3,1/3,1/3) and with the matching signs; it can meet only one cube corner. This leaves precisely two parity tetrahedra of cube corners and eight reflected tetrahedra with one cube corner and three axial vertices. All ten hit a pole inequality with equality. Any tetrahedron at greater radius would scale down to one of these and therefore violate a pole; thus the *only* possible scale is `a=sqrt(5/6)`.

The ten phases split into two groups. Within either group the largest cross-tail product is at least 368/9. Therefore original midpoint bodies have dot at most (64−368/9)/(5/6) < 28. Leech root products are multiples of 32 (replay `quantize.py` in the archived `tetra_tail27_20261121`), so midpoint products are multiples of 8. Each group's unit body inner products are consequently in `{-12,...,3}/12`. The rational Gegenbauer certificate below caps each group at 1,197. Without any midpoint-pair layer, even crediting the entire Leech shell and 300 auxiliaries/poles without any compatibility charges, the resulting count is at most **206,436**, below [210,108](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1).

There is also a necessary condition for a hybrid. Any full tetra packet and an original-scale opposite-tail midpoint pair sharing an owner endpoint are incompatible: their unscaled body dot is at least 48, and the tetra frame identity forces some absolute tail dot at least sqrt(48*32/3). Thus the maximum total dot is at least `48*sqrt(5/6)+sqrt(512)>64`; the signs of the midpoint pair allow this absolute value. Such a hybrid must move both layers together and pay the union of all original midpoint pairs incident to the claimed endpoints. This is not an exclusion of all hybrids, unequal tail lengths, nonregular tetrahedra, or constructions changing the poles.

```python
from itertools import product
from fractions import Fraction as Q
P=[tuple(v for v in product((-12,12),repeat=3) if v[0]*v[1]*v[2]==p*12**3) for p in (-1,1)]
for s in product((-1,1),repeat=3):
 P.append((tuple(12*a for a in s),)+tuple(tuple((-20 if i==j else 4)*a for i,a in enumerate(s)) for j in range(3)))
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
assert len({frozenset(x) for x in P})==10
for T in P:
 for i,u in enumerate(T):
  assert sum(sorted(abs(x) for x in u)[-2:])<=24
  for j,v in enumerate(T): assert dot(u,v)==(432 if i==j else -144)
for block in [(0,2,5,7,8),(1,3,4,6,9)]:
 for i,j in product(block,repeat=2):
  assert max(dot(u,v) for u,v in product(P[i],P[j]))>=368
roots=[Q(i,12) for i in (-6,-5,-2,-1,3)]
def f(t):
 r=Q(1)
 for a in roots:r*=t-a
 return r
def G(x):
 out=[Q(1),x]
 for k in range(1,5):out.append(((24+2*k-2)*x*out[-1]-k*out[-2])/(24+k-2))
 return out
A=[G(x)+[f(x)] for x in map(Q,range(6))]
for i in range(6):
 j=next(j for j in range(i,6) if A[j][i]); A[i],A[j]=A[j],A[i]
 A[i]=[a/A[i][i] for a in A[i]]
 for j in range(6):
  if j!=i:A[j]=[a-A[j][i]*b for a,b in zip(A[j],A[i])]
coef=[row[-1] for row in A]
assert min(coef)>0
for i in range(-12,4):
 x=Q(i,12); assert sum(c*p for c,p in zip(coef,G(x)))==f(x)<=0
b=f(Q(1))/coef[0]; assert 1197<b<1198
assert 196560+300+8*int(b)==206436<210108
print(coef,b,'standalone ceiling',206436)
```

### 33D: dense one-erasure and full-sign banks need a whole-layer rebuild

Pin the [370,556-point witness](../verifications/improved/dim33-root-star-exchange/witness.npz) by SHA-256 `bda549debc08b487691747376cb8a4309c9f382bced78cb0b47b29979e0c0960`. Its 131,072 dense rows are a Cheng–Sloane coset on coordinates 0–31, with coordinate 32 zero (squared norm 32, inner-product cap 16).

For a new unit-amplitude sign row with one zero in an ordinary coordinate, the common sign length is 31, and an old dense conflict occurs at Hamming distance at most 7. The exact quotient-weight enumerator below finds that **each such row conflicts with 196–240 old dense rows**, independent of the zero location. This does not require keeping any sparse row. For an unnormalized full-sign row (33 signs, squared norm 33), an old conflict again means projected distance at most 7, since `16 < sqrt(32*33)/2 < 18`. Here every projection outside the old binary coset conflicts with at least 36 old dense rows; a projection in the coset has exactly one blocker. Two full-sign rows with the same projected word are incompatible with one another. A different one-zero row at the original zero position uses the same exact outside-coset calculation and cannot have a projection in the original coset. Consequently, even allowing arbitrary mixing of all these donors, **no trade releasing at most 35 old dense rows can increase the dense-layer count**. No claim about arbitrary releases ≥36 or amplitudes other than these sign rows.

An actual redesign can search variable one-zero supports simultaneously: pair products force at least eight differing signs on the intersection of the two supports, whether or not the zero positions agree. Equivalently this is a family of edges of the 33-dimensional binary cube with minimum inter-edge endpoint Hamming distance eight (one erasure is expanded into its two signs), a fixed-protected-length case of [box codes](https://arxiv.org/abs/2501.05593). A bank of at least 131,093 would beat the current Carder comparator of 370,576 if our 239,484 sparse rays are retained; all of them have L1 norm at most 16, so they impose no additional restriction on the one-zero redesign. No such larger bank has been found by this check.

```python
# Usage: python verify.py dim33-root-star-exchange/witness.npz
import sys,math,hashlib,numpy as np
q=open(sys.argv[1],'rb').read()
assert hashlib.sha256(q).hexdigest()=='bda549debc08b487691747376cb8a4309c9f382bced78cb0b47b29979e0c0960'
z=np.load(sys.argv[1])
G=list(map(int,z['dense_generator']))
assert len(G)==17 and max(G)<1<<32
assert sorted(z['dense_positions'])==list(range(32))
def counts(j):
 n=32-(j is not None)
 def cut(v):
  return v if j is None else (v&((1<<j)-1)) | ((v>>(j+1))<<j)
 bas={}
 def red(v):
  for i,x in sorted(bas.items(),reverse=True):
   if v>>i&1: v^=x
  return v
 for g in G:
  x=red(cut(g))
  if x:bas[x.bit_length()-1]=x
 assert len(bas)==17
 pos=[i for i in range(n) if i not in bas]
 def encode(v):
  v=red(v)
  return sum((v>>i&1)<<k for k,i in enumerate(pos))
 K=1<<len(pos); ids=np.arange(K,dtype=np.int32)
 f=np.zeros((8,K),dtype=np.int32); f[0,0]=1
 for i in range(n):
  p=ids ^ encode(1<<i)
  for w in range(7,0,-1): f[w]+=f[w-1,p]
 assert (f.sum(1)==[math.comb(n,k) for k in range(8)]).all()
 admiss=f.sum(0)
 if j is None:
  nearest=np.argmax(f>0,axis=0)
  print('blocker minima by distance',{w:int(admiss[nearest==w].min()) for w in sorted(set(nearest))})
 return int(admiss.min()),int(admiss.max()),int(np.argmax(f>0,axis=0).max())
a=counts(None)
b=[counts(j) for j in range(32)]
print('fixed coordinate',a)
print('moving coordinate range',min(b),max(b),set(b))
```

### 26D: continuous midpoint phases do not unlock radial copies of omitted Leech roots

Use the same [201,212-point v0.2 witness and continuous-motion certificate](continuous-midpoint-components-26d-20261201.md). Keep every nonmidpoint point and every midpoint body, keep the 954 locked components fixed, allow the other 128 components arbitrary paired tail directions (not just the guaranteed small-angle interval), and ask for a norm-squared-128 addition of the form `(a f,x,y)`, where `a>=0` and `f` is any omitted original Leech root. We found an exact exclusion for **all 4,480 omitted directions**, including arbitrary real tails and scales.

- The fixed poles require `|x|+|y|<=8`. For any of the 4,416 midpoint endpoint roots, some midpoint body has ordinary dot 96 with `f`. The two opposite tail signs force `96a<=64` irrespective of phase, so squared norm is at most `128*(2/3)^2+64<128`.
- For the other 64 roots, keep the 196 integer nonmidpoint guards, 104 rational nonmidpoint guards and the unchanged midpoint tail pairs. Ignore all moving midpoint constraints and the entire retained equator. At each direction, every kept constraint is a halfspace in the three variables `a,x,y`; `0<=a<=1` follows from target norm. The resulting bounded polytope can be relaxed further by selecting only some of its original constraints. Its maximum squared norm occurs at a vertex, found by exact enumeration of triples of tight planes of the relaxed polytope. The largest of the 64 exact relaxed maxima is `19229482472/237498921 < 81`, far below 128.

This does not close new body directions off the Leech rays, removal of incumbent guards, changes in midpoint bodies, or non-antipodal replacement. Do not spend more search on the omitted-root parallel direction family under these hypotheses.

For replay, save the earlier certificate's Python block as `lower_pilots/20261201_continuous26/verify.py`, and run the following from the containing directory with the pinned v0.2 NPZ and canonical `L.npy` (SHA-256 `68b3f12fa1d7024c6e3fafd91b3ea616526ccb1299b76c3b6e6e7d53d89ff302`). The floating convex hull is only a shortcut for choosing a subset of real guard rows; exact bounds are on the bounded relaxation using those rows, so no numerical facet-discovery completeness is assumed.

```python
import sys,itertools as it,math
from fractions import Fraction as QF
import numpy as np
from scipy.spatial import ConvexHull,HalfspaceIntersection
source_leech=sys.argv[2]
sys.argv=sys.argv[:2]
exec(open('lower_pilots/20261201_continuous26/verify.py').read())
L=np.load(source_leech).astype('int64')
e=A['midpoint_endpoints']
assert np.all(L[e].sum(1)==2*X[M,:24])
ids=np.setdiff1d(A['deleted_leech_indices'],np.unique(e))
assert len(ids)==64
def cross(x,y):return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def exact(H):
 out=set()
 for i,j,k in it.combinations(range(len(H)),3):
  a,b,c=[H[z][:3] for z in (i,j,k)]
  x,y,z=cross(b,c),cross(c,a),cross(a,b)
  D=dot(a,x)
  if not D:continue
  B=tuple(sum(e*H[h][3] for e,h in zip(q,(i,j,k))) for q in zip(x,y,z))
  if D<0: D,B=-D,tuple(-t for t in B)
  if all(dot(h[:3],B)<=h[3]*D for h in H):out.add(tuple(QF(t,D) for t in B))
 return out
res=[]
for i in ids:
 f=L[i]
 H=[(1,0,0,1),(-1,0,0,0)]
 for V,d in ((Y,np.ones(len(Y),dtype='int64')),(Q,ds)):
  H.extend((int(g),int(x),int(y),64*int(k))for g,(x,y),k in zip(V[:,:24]@f,V[:,24:],d))
 for a in [-4,4]:
  b=int((U[~free &(T[:,1]==a)]@f).max())
  H.extend([(b,4,a,64),(b,-4,-a,64)])
 simple=[]
 for h in H:
  g=math.gcd(*h); simple.append(tuple(t//g for t in h) if g else h)
 H=sorted(set(simple))
 # Include a=0 and a=1 and a literal blocking box from the extant pure tail poles.
 core={(1,0,0,1),(-1,0,0,0)}
 for a,b in it.product((-1,1),repeat=2):
  h=(0,a,b,8); assert h in H; core.add(h)
 A1=np.array(H,dtype='f8')
 o=np.array([.25,0.,0.])
 k=A1[:,3]-A1[:,:3]@o; assert min(k)>0
 ix=ConvexHull(A1[:,:3]/k[:,None]).vertices
 H2=sorted(set(H[j] for j in ix)|core)
 E=exact(H2); assert E
 radi=sorted((128*a*a+x*x+y*y,(a,x,y))for a,x,y in E)
 if radi[-1][0]>=128: print('survive',i,len(H2),radi[-1],flush=True)
 res.append((radi[-1][0],int(i),len(H2)))
print('survivors',sum(v>=128 for v,_,_ in res), 'max',max(res),'top',sorted(res)[-8:])
assert len(A['deleted_leech_indices'])==4480
assert set(map(int,np.unique(e))).issubset(set(map(int,A['deleted_leech_indices'])))
assert max(res)[0]==QF(19229482472,237498921)<81<128
assert QF(128)*QF(2,3)**2+64<128
```


### 34D: the Grassl `[34,18,8]` carrier cannot extend its fixed-erasure half by moving only the new rows

Use [Grassl's `[34,18,8]` construction](https://www.codetables.de/BKLC/BKLC.php?k=18&n=34&q=2), shortening the displayed `[38,22,8]` at positions 35–38 (one-based). Every trial point uses the signs of one of its `262144` codewords, replacing exactly two coordinates by zeros. All norms squared are 32. For erasure supports `E,F` the exact conflict criterion for the XOR word `D` is `34-|E∪F|-2|D\(E∪F)|>16`. This is an alternative carrier; it does not presume that the repository's incumbent dense rows use Grassl's code.

- For 560 of the 561 fixed erasure pairs, the within-support forbidden differences contain `u,v,u+v`; their four-element binary subspace gives a disjoint clique partition and caps that fixed-support layer at **65,536**. This also rules out a 17-dimensional affine layer at those supports.
- The sole other pair is `F={32,33}` (zero-based). The forbidden differences lie on one affine hyperplane; its kernel gives **131,072** legal points. There are exactly 80 weight-eight differences containing both positions of `F`, all outside that kernel. Each gives a fixed forbidden partner of every new opposite-coset point with **any** erased pair: at most six sign differences survive and the shared support has size at least 30. Consequently using only one of those differences gives an injection from added opposite-coset words to necessarily removed original words. Two rays from the same word conflict even with different erased pairs. Hence adding arbitrary new erasure supports while retaining the original erasure support on the surviving incumbent coset cannot increase the dense layer. This does not exclude changing supports on the two cosets jointly.
- Every erasure pair is contained in at least one weight-eight difference. If all words were kept, each word's own erasure choice would therefore create a conflict with some other word regardless of the latter's choice. This rules out the full `262144` bank even for arbitrary choices of supports, but **not** an intermediate nonlinear bank larger than `131072`. No new lower bound is claimed.

Exact replay (Python 3.10+, integer masks). The 18 masks below are the shortened matrix, in the row-elimination order obtained by eliminating the last four coordinates from last to first and selecting the first available pivot row.

```python
from itertools import combinations
G = [15737028626,1442840622,14506033219,2627764352,1509982469,15311307277,
     14596211712,2896168967,16106164233,17022590990,916471816,16081059844,
     3196223499,13396869135,13223100420,16310599695,3328213003,4278190080]
C = [0]
for g in G:
    C += [g ^ x for x in C]
assert len(set(C)) == 2**18
assert min(x.bit_count() for x in C[1:]) == 8
assert all(x.bit_count() % 2 == 0 for x in C)
W = [(i,x) for i,x in enumerate(C) if x.bit_count() == 8]
assert len(W) == 988
F = (1<<32) | (1<<33)
for a,b in combinations(range(34),2):
    E = (1<<a) | (1<<b)
    assert any(x&E == E for _,x in W)
    S = {i for i,x in W if x&E}
    if E != F:
        assert any(i^j in S for i in S for j in S)
    else:
        assert all((i&60261).bit_count()%2 == 1 for i in S)
assert sum(x&F == F for _,x in W) == 80
```


### 27D: two pure continuous motions of all paired midpoint tails are locally locked

Pin [Takhanov's 210,108-point witness](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). Keep each of its 13,248 distinct midpoint bodies, keep antipodal tail pairs at each body and fix all other rows. Each initial representative tail has two coordinates of magnitude 4 and one missing coordinate. Allow either (a) every direction to move in its original coordinate plane, or (b) every direction to move in the plane spanned by its initial direction and its missing coordinate axis. Angles are real and independent at every midpoint body. In each of these **two separate** families there is no nontrivial feasible motion in a neighborhood of the initial configuration. This is not a result about mixed in-plane plus out-of-plane motion, wholesale body/guard replacement, or the kissing number itself.

For each body with tail representative `t_i`, any tangent velocity in the chosen mode is `v_i D_i`, where `D_i` is the missing basis vector or its cross product with `t_i`. At a tight cross constraint with a fixed guard, differentiate `b_i·g_body+|t_i·g_tail|<=64`: when the absolute value is at zero, a nonzero change of its argument is forbidden in either direction; otherwise the signed derivative must be nonpositive. This eliminates the tested velocity signs exactly. For an orthogonal tight midpoint pair in the in-plane mode, the two angular speeds agree because the derivative is proportional to their difference. The 14,144 such edges give 3,142 speed groups. For different planes, the tight absolute product is 16, and the signed derivative has two nonzero coefficients. If one speed takes the sign that increases it, the other speed must take the compensating sign. This supplies 2-SAT implications, a necessary relaxation even when speeds differ in magnitude. Every nonzero sign implies its own negation, in each mode separately. For local isolation, if feasible distinct configurations approached the incumbent, divide coordinate differences by their total Euclidean norm and take a convergent subsequence of unit normalized secants. The limit is a nonzero velocity satisfying the same tangent constraints and lying in the specified planes, a contradiction. No second-order assumption or fixed uniform speed is needed.

Exact replay against the pinned NPZ: supply its path as the sole argument. NumPy and SciPy required; integer-magnitude bounds below ensure binary32 matrix products are exact.

```python
import hashlib, pathlib, sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

raw=pathlib.Path(sys.argv[1])
assert hashlib.sha256(raw.read_bytes()).hexdigest()=="8b704bb49503e3a4f6ad6b567690a7a2a9abfb30600f453313eb0510e6d29a94"
p=np.load(raw)
X=p["added_integer"].astype("int64")
M=p["midpoint_rows"]
U,owner=np.unique(X[M,:24],axis=0,return_inverse=True)
n=len(U)
assert n==13248 and np.all(np.bincount(owner)==2)
T=np.zeros((n,3),dtype="int64")
for j,i in enumerate(owner):
    T[i]=X[M[j],24:]
assert np.all((T*T).sum(1)==32)
signed=(T[owner]*X[M,24:]).sum(1)
assert len(np.unique(np.c_[owner,signed],axis=0))==2*n and np.all(abs(signed)==32)
m=np.argmax(T==0,axis=1)
assert np.all((T==0).sum(1)==1) and np.all(np.abs(T[T!=0])==4)
openings=np.eye(3,dtype="int64")[m]
tangents=np.cross(openings,T)
G=X[np.setdiff1d(np.arange(len(X)),M)]
assert len(G)==300 and abs(U).max()<=8
guard_d=T@G[:,24:].T
guard_active=(U@G[:,:24].T+abs(guard_d)==64)
assert guard_active.any(1).all()
U0,T0=U.astype("float32"),T.astype("float32")
# Exact: products/partial sums are integers bounded by 24*8^2 and 3*4^2.
E0=[]; E16=[]
for i in range(0,n,256):
    ids=np.arange(i,min(i+256,n))
    b=U0[ids]@U0.T; d=T0[ids]@T0.T
    x,y=np.where((b+abs(d)==64)&(ids[:,None]<np.arange(n)))
    e=d[x,y].astype("int64"); x=ids[x]
    assert np.all(abs(e[m[x]!=m[y]])==16)
    E0.append(np.c_[x[e==0],y[e==0]])
    E16.append(np.c_[x[abs(e)==16],y[abs(e)==16],e[abs(e)==16]])
O=np.concatenate(E0)
J=np.concatenate(E16)
assert len(O)==14144 and np.all(m[O[:,0]]==m[O[:,1]])
k,c=connected_components(coo_matrix((np.ones(len(O)),(O[:,0],O[:,1])),shape=(n,n)).tocsr(),directed=False)
assert k==3142
x,y,d=J.T
for name,D,Q in (("out-of-plane",openings,np.arange(n)),("in-plane",tangents,c)):
    q=int(Q.max()+1)
    N=2*q
    neg=lambda k:(k+N)%(2*N)
    s=[];t=[]
    def imply(u,v):
        s.extend([u.ravel(),neg(v).ravel()])
        t.extend([v.ravel(),neg(u).ravel()])
    keys=2*np.arange(q)
    imply(keys,neg(keys+1))
    h=D@G[:,24:].T
    for sig in (0,1):
        bad=(guard_active&(h!=0)&((guard_d==0)|((1-2*sig)*h*guard_d>0))).any(1)
        a=2*Q[bad]+sig
        imply(a,neg(a))
    ix=(d*(D[x]*T[y]).sum(1)<0).astype(int)
    iy=(d*(D[y]*T[x]).sum(1)<0).astype(int)
    assert np.all((D[x]*T[y]).sum(1)!=0) and np.all((D[y]*T[x]).sum(1)!=0)
    imply(2*Q[x]+ix,2*Q[y]+1-iy)
    imply(2*Q[y]+iy,2*Q[x]+1-ix)
    s=np.concatenate(s);t=np.concatenate(t)
    E=coo_matrix((np.ones(len(s),dtype=bool),(s,t)),shape=(2*N,2*N)).tocsr()
    k,ids=connected_components(E,directed=True,connection="strong")
    assert np.all(ids[:N]!=ids[N:])
    r,t=E.nonzero()
    dag=coo_matrix((np.ones(len(r),dtype=bool),(ids[r],ids[t])),shape=(k,k)).tocsr()
    todo=set(zip(ids[:N],ids[N:]))
    for a,b in todo:
        stack=[a];seen={a}
        while stack and b not in seen:
            z=stack.pop()
            for w in dag.indices[dag.indptr[z]:dag.indptr[z+1]]:
                if w not in seen:
                    stack.append(w);seen.add(w)
        assert b in seen
    print(name, "components", k, "unique tested paths", len(todo), "feasible nonzero signs",0)
```


### 35D: three coupled triangle phases on the shortened 32D layer cannot replace it

Replace any three of the 32 equally weighted binary coordinates by three equilateral triangles, on three orthogonal 2D planes. There are 29 binary coordinates and three triangle positions, with every component of squared norm 1, total squared norm 32, and dimension 35. The difference cost between two words is `2*d_binary + (3/2)*d_ternary`, which must be at least 16. Try whole cosets of the corresponding `[29,14,8]` shortening of the pinned even `[32,17,8]` dense code from [the 33D witness](../verifications/improved/dim33-root-star-exchange/witness.npz), each paired with one ternary tag of length three. This is a different mixed-alphabet whole-layer carrier, not a weighted binary deformation. It could in principle offer as many as 27 cosets before cross-constraints, so it needs at least nine to beat the old 131,072-direction layer at fixed sparse count.

The replay below computes the exact coset-leader distance by a min-plus binary-coordinate DP, for **all 4,960 shortenings**. All have covering radius 7. Even weights in the base code make coset parity well defined. Distinct cosets of the **same parity** have even distance at most 6, so their ternary tags must be at distance 3 (distance 2 would cost at most 15). There can be at most three tags in either parity class, because their first triangle symbols must be pairwise distinct. Two different tags at the same coset are also incompatible, and distinct cosets with the same tag would need distance at least 8. Thus the complete scheme has at most **six cosets = 98,304 rays**, for *any* three coordinates shortened and arbitrary triangle rotations in their own planes. Even granting all 284,292 other incumbent rays for free gives at most 382,596, below Carder's 415,364. No sparse compatibility was assumed to get this upper bound on the proposed layer.

This does not exclude incomplete cosets, a different binary carrier whose same-parity quotient has distance-eight differences, unequal block weights, or other mixed-alphabet geometries. It is not a kissing-number upper bound.

```python
from itertools import combinations
from collections import Counter
import numpy as np

G0=[1324400769,614502530,1214288004,508579976,1821397136,4197499040,
    2864709824,3529539840,2120274432,3093304320,3623933952,3428868096,
    518062080,2998009856,1953759232,3638034432,4278190080]
assert all(x.bit_count()%2==0 for x in G0)
C=[0]
for g in G0:
    C += [g^x for x in C]
assert len(set(C))==2**17 and min(x.bit_count() for x in C[1:])==8

def quotient_radius(I):
    G=G0[:]
    for i in I:
        k=next(j for j,x in enumerate(G) if x>>i&1)
        a=G.pop(k)
        G=[x^(a if x>>i&1 else 0) for x in G]
    B={}
    for x in G:
        while x:
            j=x.bit_length()-1
            if j not in B:
                B[j]=x
                break
            x^=B[j]
    assert len(B)==14
    rest=[i for i in range(32) if i not in I and i not in B]
    assert len(rest)==15
    basis=sorted(B.items(),reverse=True)
    def sig(x):
        for i,g in basis:
            if x>>i&1:x^=g
        return sum(((x>>i)&1)<<j for j,i in enumerate(rest))
    d=np.full(1<<15,100,dtype=np.int16)
    d[0]=0
    ids=np.arange(len(d),dtype=np.int32)
    for j in range(32):
        if j not in I:
            d=np.minimum(d,d[ids^sig(1<<j)]+1)
    return int(d.max()),int((d>=7).sum())

hist=Counter(quotient_radius(I) for I in combinations(range(32),3))
assert hist=={(7,3):4480,(7,4):192,(7,5):192,(7,6):96}
assert 6*2**14+(415364-2**17)==382596<415365
print(hist)
```

## Finite searches that did not improve the bound

- **27D, fixed-incumbent triangle trines.** On the pinned Takhanov v1 stock, a bounded test used 508 seeds and 12,188 admissible triples of omitted, pairwise contacting Leech vectors. All eight signed orientations were tested for the 10,331 triples with at most two compulsory blockers; none permitted a strictly positive three-point trade. This was a sampled family, not all triples or arbitrary matching. Do not rerun these orientations with the same seed selection as a new idea.
- **34D, one weighted 32-point bank.** The norm-32 pattern with heavy coordinate 0, middle coordinates 10,22,26,28,29 and unit coordinates 5,17,21 can replace 16 stars if the octad count remains constant. On the tested incumbent it instead conflicts with four octads (indices 729, 852, 1473, 1582 in that stock). Exact support enumeration found no four-octad refill with the rest held fixed and no repair when one additional octad was allowed to move while preserving the surviving stars and heads. This does not rule out a new carrier, a different support, or simultaneous changes of more layers. The hypothetical 391,020 was never a witness.

## How to continue without repeating this work

Record the source commit, the freely variable layers, the finite candidate family and the objective (additions **minus the union** of deletions) before running a search. Reject an entire family analytically when its best possible count cannot beat the same-scope comparator. For a surviving 27D family, let omitted Leech endpoints be decision variables rather than fixing the incumbent's holes: activating a packet activates all of its forced omissions once, and the packet and midpoint choices must satisfy their mutual geometric conflicts. A numerical optimizer can propose a witness; only a complete exact replay certifies it. Do not treat an unsuccessful search with a capped neighborhood as impossibility outside that neighborhood.

### 26D: four axial lifts over a contact-triangle centroid

Use [Takhanov v0.2's 201,212-point certificate](https://github.com/k-nic/KissingNumbers/blob/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d26_certificate.npz), SHA-256 `35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec`, and its indexed Leech shell (NPY SHA-256 `68b3f12fa1d7024c6e3fafd91b3ea616526ccb1299b76c3b6e6e7d53d89ff302`). For a triangle of mutually contacting Leech roots `u,v,w` (raw norms squared 128 and pair products 64), put `S=u+v+w`. Insert four points with source body `S/sqrt(12)` and tails `(8,0),(-8,0),(0,8),(0,-8)`. All four have squared norm 128 and legal mutual products; retaining the four diagonal poles is legal. The only incompatible equatorial points are the three owners, since every other root has product at most `192/sqrt(12)<64` against the body. This is a valid four-for-three trade on bare Leech, not a trade on the actual incumbent.

On the incumbent, a bounded panel tested 10,344 different triangles. Enumerate the 64 omitted roots not used as midpoint endpoints in index order; for each, take its first 16 omitted contact neighbors by index (or all if fewer) plus 16 kept contact neighbors without replacement using NumPy default_rng seed 261230, then take every contacting pair from that pool and deduplicate sorted triangle triples. For every integer or rational incumbent row `(b,t)/d`, set `P=b·S` and `H=64d-8 max(|t_1|,|t_2|)`; all H are nonnegative. A new point conflicts with this row exactly when `P>0 and P²>12 H²`. Add to that count the number of owners still in the equator. The best single packet required 176 removals for 4 additions (net −172), achieved at indices `(20440,20504,89612)` and `(20384,20560,89612)`. This is a reproducible finite screen, not a universal exclusion of all triangle choices or a joint reconstruction of compatible midpoint banks. Do not enlarge the same single-packet panel for a +1 search; move the interacting layers together or change the body model.

### 40D: weight-9 or weight-10 uniform sign bank on a single new support

Start from [the 1,139,120-point Smart–Edel–Rains–Sloane stack](../verifications/recovered/dim40-smart-ers/) with the 4,267 Smart octads, source SHA-256 `0566ebf4da8b4997c9a782ea537ba3f35125d9c53201fa0cd94551a803ac47e2`. The candidate uses any fixed support T of size 9 or 10, arbitrary signs of identical magnitude on it, and no other new support. It is automatically compatible with the entire dense and root layers: the possible normalized dot products are at most sqrt(|T|/40) and 2/sqrt(2|T|), respectively. Its within-bank signs must have Hamming distance at least 3.

**Exact support check.** Mark the 56 five-subsets in every Smart octad (238,952 distinct forbidden sets). Enumerate independent subsets by extending a sorted list P only with larger x, rejecting the extension iff at least one of its four-subsets F has F∪{x} marked. The counts for |P|=0 through 8 are 1,40,780,9880,91390,419056,306005,714,0, so every T above hits at least one octad in ≥5 points. A separate direct pass checked for every Smart octad B that the union of A∖B over octads A with |A∩B|=4 is all 32 coordinates outside B (zero failures out of 4,267). Consequently, if the only known hit contains all of B, choose any x in T∖B and use one such A containing x: 5≤|A∩T|≤6. Thus there is always an octad overlapping T in s∈{5,6,7}.

Fix that octad and let a new bank have m sign patterns. Identical restriction to the s overlap coordinates leaves a binary length |T|−s code of distance ≥3, whose cardinality is at most floor(2^(|T|−s)/(|T|−s+1)) by disjoint Hamming balls of radius 1. For s=5,6,7 this is at most 5,3,2, respectively. Each distinct restriction deletes 2^(7−s) different even-parity old rows on that octad because dot s≥5 exceeds sqrt(8|T|)/2. Distinct restrictions delete disjoint old rows, so the single octad charges at least m deletions already (≥8/5 or ≥4/3 times m for s=5 or 6). No net-positive exchange of this form, even with a nonlinear sign code. This does not exclude several supports sharing deletions, nonuniform amplitudes, or starting from the later QR split or Carder stack. It is a distinct obstruction from the preceding Walsh bank on one signed old octad.

### 27D: the complete norm-six Leech carrier with safe uniform scaling cannot beat Takhanov

Keep the complete 196,560-vector minimal shell of the Leech lattice in the equator. For each added point use `(sqrt(2/3) x, sqrt(1/3) y)` with x a normalized Leech vector of squared norm 6 and y an arbitrary unit vector in R^3. There is no prescribed list of tails, no common orientation, and multiple tails per body are allowed. This radius is automatically compatible with the equator: for a minimal u and a norm-six v, `||v-u||^2 >= 4` gives `u·v <= 3`, so the lifted normalized product is at most 1/2.

For any two additions the body product U is in `{-6,-4,-3,-2,-1,0,1,2,3,4,6}/6`: the lattice is integral and for bodies distinct up to sign both sum and difference have squared norms at least 4. The tail product V is in `[-1,min(1,3/2 - 2U)]`. The [exact verifier](norm6-shell-27d/verify.py) uses a nonnegative linear combination of products of the normalized spherical Gegenbauer kernels in dimensions 24 and 3. It verifies the nonpositive sign on the entire continuous interval for each allowed U using exact rational Bernstein subdivision. The constant coefficient is positive and the diagonal/constant ratio is exactly `185098175641/14000000`. The usual positive-semidefinite sum argument bounds the added layer by **13,221**. Thus this equator plus this layer alone is at most **209,781**, short of [Takhanov's 210,108](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1) by 327. Not a bound for additional distinct carriers, removal of equatorial roots and changing the scale, variable amplitudes, or arbitrary 27D configurations. Do not enumerate more tails within the stated family.

### 35D: arbitrary six-dimensional phases cannot enlarge the complete shortened coset layer

The 35D shortening calculation above is not limited to triangles. Keep any of its `[29,14,8]` binary carriers C; for each selected quotient coset use every binary sign vector in that coset, and attach an arbitrary fixed phase vector of squared norm 3 in the remaining R^6. The phase need not split into planes or have discrete coordinates. Two distinct phase copies of the same coset cannot coexist: an identical binary row has product 29, and the two phases can subtract at most 3, still above 16.

The pinned quotient computation, independently replayed, shows covering radius 7 for all 4,960 shortenings. Since C is even, a difference of two distinct cosets in the same parity class has an even coset leader of weight at most 6. Take a binary pair attaining this distance; its product is at least 29−2×6=17. Therefore the two phase vectors have inner product at most −1. Within either parity, if there are m phases their sum has squared norm at most 3m−m(m−1)=m(4−m). Necessarily m≤4, and equality forces a centered regular tetrahedron. Thus even all continuous phases give at most eight complete cosets, exactly the size of the old 131,072-point layer. Even granting all 284,292 other points from the pinned 415,364 comparison for free, this cannot reach 415,365. This does not exclude phases changing per word, joint redesign of the sparse layer, or another binary quotient.

### 26D: mixing every uniform safe-radius Leech shell is still insufficient

Keep all 196,560 normalized minimal Leech vectors on the 24D equator. An allowed addition has body `v/m` for any Leech vector v of squared norm `2m` with m≥3, and any 2D tail of norm `sqrt(1−2/m)`. Shells and tail directions may be freely mixed; different rows can have the same body. Such a body is safe against every equatorial point by `||v−u||²≥4`, giving `v·u≤m` for a minimal u. Also allow *arbitrary* extra bodies of norm at most 1/2, with the corresponding 2D tail, which includes pure poles and safely attenuated norm-four radial copies.

For m=3 and m=4, normalization of the body product `U=v·w/(2m)` gives permitted tail products `V≤3/2−2U` and `V≤1−U` respectively. Integrality and the minimum norm of the Leech lattice give `2m U∈{−2m,2m} ∪ ([−2m+2,2m−2]∩Z)`. The [exact rational positive-kernel verifier](mixed-leech-shells-26d/verify.py) gives **3,331** norm-six points and **547** norm-eight points at most. The tail kernels here are the normalized circle polynomials, with `T_j(cos θ)=cos(jθ)`; the Bernstein checks cover the continuous intervals.

Cut the tail circle into twelve sectors. For m=5, two tails in one sector contribute at least `(3/5)cos(π/6)>1/2`; body products are multiples of 1/25 and therefore at most −1/25. Body norm squared 2/5 and the squared-sum inequality allow at most 11 per sector, hence **132**. For *all* m≥6 together the tail contribution in a sector is at least `(2/3)cos(π/6)` and body norm squared at most 1/3. Body products are strictly below −1/15, giving at most five per sector, hence **60**. Arbitrary small bodies of norm at most 1/2 similarly allow at most two in each sector, hence **24**.

Thus even ignoring every conflict between the classes to help the scheme, the total is at most **200,654**, short of [Takhanov's 201,212](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2). This does not exclude general non-shell body directions, variable attenuation on the low shells, or deleting equatorial roots and building a different midpoint/short-shell mix. Not an upper bound on the kissing number.

### 33D: four-erasure five-dimensional phases, four-far-syndrome gate

Shorten the pinned even `[32,17,8]` code above in four coordinates to obtain a `[28,13,8]` carrier. Give each chosen complete coset a single arbitrary phase vector of squared norm 4 in the remaining five coordinates. A gain over the old 131,072-point dense layer needs at least 17 cosets. Within a fixed parity, if the radius of the quotient is 7 then the leader distance is at most 6, so phase products must be nonpositive. Opposite-parity differences with leader distance at most 5 require strictly negative phase products. One cannot use the same coset twice, since even opposite phases only reduce the identical binary-row product from 28 to 24.

In a set of m nonpositive-pair phases in five dimensions, the Gram-matrix nullity is at least m−5. Decompose its graph of strictly negative entries into components. A singular component has a positive null vector, unique up to scale by Perron–Frobenius applied to four times the identity minus its Gram matrix; nonsingular components contribute no kernel. Each singular component has at least two vertices, so m≤10. An opposite-parity phase must have at least one leader-distance-seven neighbor in each singular component (otherwise it has strictly negative product with every phase in a positive linear dependence, which is impossible).

If the four weight-seven syndromes are affinely independent, the graph of distance-seven edges between opposite parity classes is a disjoint union of 4-cubes, with parts of size eight: each of the four odd generator syndromes is linearly independent. A 10+7 split is impossible, as each vertex on the size-seven side requires five distance-seven neighbors. A 9+8 split is also impossible. Each vertex of the side of size eight needs all four cube neighbors on the side of size nine. In each connected 4-regular bipartite cube a nonempty proper subset of a side has strictly more neighbors than its size (count edges and use connectedness). If the eight vertices occupy multiple cubes, at least ten neighbors are needed. If they occupy one cube, they force its entire opposite side; the ninth vertex then has no distance-seven neighbor, although it needs at least three. Any larger admissible bank would contain a 17-coset sub-bank, so this entire gate cannot improve the dense layer.

A bounded panel (first 16 lexicographic shortenings and 112 drawn uniformly without replacement from the rest, fixed NumPy seed 202612010500) had quotient radius seven in all 128 and satisfied this structural exclusion in **57**. The panel is not exhaustive. A distinct shortening had 64 weight-seven syndromes and is not eliminated by the gate. No claim about other shortenings, phases varying per row, sparse exchanges, or the full kissing number.

### 33D: even the rich four-erasure quotient rejects an orthogonal separator phase

Pin zero-based erased coordinates `(0,1,2,5)` in the previous `[28,13,8]` carrier. Its quotient has radius seven and 64 distance-seven differences D. Suppose one selected phase is orthogonal to every selected phase of the other parity. Translate its quotient label to zero. Then opposite-parity labels must belong to D (distance five or less would require a strictly negative phase product). Any at least eight labels within D would have each label at distance six from at least six others, since a distance-four pair forces antipodal phases and the distance-four graph can only be a matching. But the distance-six graph on D has empty 6-core, by [exact replay](phase-carrier-33d/verify_orthogonal.py), so the opposite side has at most seven labels.

A 17-coset bank would therefore have at least ten labels on the separator's side, and exactly seven on the other by the five-dimensional nonpositive-product bound of ten. Those seven phases lie in the 4D orthogonal complement to the separator, hence have at least three independent singular negative-entry components. Each remaining same-parity label h has at least three distance-seven neighbors among them. Thus `|D∩(D+h)|≥3`, and actually ≥4 because translation by nonzero h pairs up the intersection. Except for at most one label antipodal to the separator, h must have leader distance six from zero (distance four demands such an antipodal phase, and distance two is impossible). The exact quotient calculation gives only ten candidates at distance six with ≥4 overlap, and among those at most six can have all distances ≥4 with distance-four pairs forming a matching. The supposed side of ten requires at least eight such labels, a contradiction.

This closes every choice of continuous phases containing such a separator in this particular shortening, including the proposed cross-Hadamard construction, without selecting its individual orientations. It does not exclude separator-free phases, other shortenings, or alternative binary carriers.

### 27D: two-flip full-sign banks with arbitrary tails are cost-neutral at best

Use Leech minimal vectors of squared norm 32 in the standard Golay coordinates. Keep the sparse two-coordinate and octad layers. For any extended binary Golay word (c), and any two-coordinate set (e), take the body with signs (s=c\mathbin{\triangle}e) and unit coordinate magnitudes in 24 coordinates, and any tail of squared norm 8 in the remaining three coordinates. Allow arbitrary subsets of bodies and arbitrary independent tails, including multiple tails per body, and allow all long Leech roots to be removed. Any added point forces deletion of the two long roots ((c,i)), (i\in e), and no other Leech root: its product with a long root of phase (c') and exceptional coordinate (i) is (24-2d(s,c')-4(-1)^{s_i+c'_i}). For (c'\ne c), (d(s,c')\ge6). The bounds for the other root layers are 8 and 16. The pair ((c,e)) for a body is unique by Golay minimum distance 8.

For each (c), view bodies as edges on the coordinates. Two distinct edges meet in a vertex exactly when the corresponding bodies have product 20, rather than 16 for disjoint edges. Thus unit tail products are at most (-1/2) on incident edges and at most zero on disjoint edges. An edge with two tails must have antipodal tails (body product 24), and is isolated; its two points cost two deletions. Otherwise, vertex degree is at most 3 by summing its incident unit tails and taking squared norm. At degree 3 those tails sum to zero. Every additional tail has nonpositive product with all three, so it must be orthogonal to all three and its edge cannot touch any of their endpoints. Consequently every degree-3 component is an isolated three-edge star, and all remaining components are paths or cycles. Each adds no more points than the distinct removed long roots. Summing over (c) needs no cross-phase constraints since the forced roots are distinct by phase.

This excludes a positive Leech trade from the complete two-flip bank by itself, even with freely varying tails and shared deletions. It does not exclude use as an exchange in a mixed bank: one edge with opposite tails really replaces two long roots for zero net change and is compatible with all other Leech roots, yielding a lever to test against a second layer, not a new bound. Nonuniform amplitudes, other Hamming distances, and sharing holes with other carriers were not tested. Comparator: [Takhanov 210,108](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1).

### 34D: matching prices all even sign banks with at most three old octad blockers

Pin the 391,004 [stock](../verifications/improved/dim34-octad-switches/) (base certificate blob `6a9e1b95d6813dcf23dd72edfe24c16b8a536f56`, then its four substitutions). Keep its dense, root, star, and rational layers unchanged. Each old octad may lose any subset of its 128 even-parity sign choices, and each new octad may use any subset of the same 128 choices. An eligible new support intersects every old support in at most five coordinates and exactly five with at most three old supports. For an old/new pair with overlap five, their projections of signs on the common five coordinates must be disjoint: equal signs give dot 20 when the squared norm is 32. Each overlap sign pattern has four even-parity completions in each bank, so the two sizes sum to at most 128. Injectively match each eligible new support to an old support of overlap five; this pays every addition with a distinct old bank's loss, even without enforcing new/new compatibility.

Exact enumeration gives `(0,1,42,339)` eligible new supports with 0–3 blockers; bipartite augmenting paths match all 382 to distinct old supports. To replay: map each 5-subset of each old support to its index (uniqueness follows from their pairwise overlap at most four). Extend an increasing prefix to length eight, adding exactly the newly completed 5-subsets at each step; prune as soon as more than three matched 5-subsets occur. Reject repeated old indices at a leaf (overlap at least six); the distinct indices are its neighbors. Run standard augmenting paths once per leaf. An independent direct intersection check of the 0–2 blocker entries agrees. This is stronger than excluding a particular choice of parity cuts; it does not cover exchanges coupled to changes in other layers.

Opening a fourth blocker admits another 1,549 supports, and the maximum matching now has size 1,283 on 1,931 candidates. Alternating reachability from the unmatched candidates yields a Hall-deficient subgraph of 1,504 candidates and 856 old supports. This is a concrete region for an actual joint sign construction, but Hall failure alone proves no gain. Do not optimize the one-blocker star: it has only one admissible candidate. A positive exchange must verify new/new and all retained layer constraints against the [391,008 comparator](https://doi.org/10.5281/zenodo.24619144).

**Four-blocker follow-up: one parity bit per overlap cannot win.** In the same fixed stock and same 1,931-support candidate list, allow every activated old/new overlap to prescribe a parity on its five common coordinates, opposite at the two ends; this is the sufficient interface test for this particular model. Allow arbitrary subsets inside all prescribed affine sign spaces and arbitrary choices of which banks to activate. A used old bank loses at least 64 signs, even when multiple activated overlaps share those losses. For a new bank, its capacity is `2^(8-r)`, where `r` is the binary rank of the all-ones mask and the 1–4 overlap masks on that support. Inconsistent right-hand sides only lower capacity. Exact XOR elimination gives capacities `8:1530, 16:358, 32:42, 64:1`, total 19,376.

An integer max-flow pays that full total: connect source to each candidate with its capacity, candidate to every overlapping old support with capacity 19,376, and each old support to sink with capacity 64. Integral augmenting paths saturate every source edge. For any chosen subset of candidate banks, restrict this full flow to their outgoing paths. Each affected old bank can fund the resulting charge because it loses at least the available 64 signs, regardless of its other constraints. Thus no positive trade is possible in this complete parity-bit family, even before new/new conflicts (which average 61 per candidate). This does **not** rule out allocating arbitrary disjoint overlap-sign patterns, changing other stock layers, or allowing additional overlaps. The earlier Hall-deficient region is therefore not a lead for single-parity half banks; it still describes the more general sign-pattern problem.

### 26D: scaled two-flip banks do permit net gains locally, but the four-tail layer alone is too small

In the two-flip Golay carrier from the preceding 27D entry, multiply all 24 body coordinates by `sqrt(2/3)` and use the four axial tails of length 4 in two new coordinates (independently rotated at each body). Norm squared is 32 and each same-body pair has product at most 16. The exact long-root blocker set still consists of just `(c,i)` for the two flipped coordinates: its dot is `24 sqrt(2/3)>16` there and at most `16 sqrt(2/3)<16` elsewhere. Thus one such packet really replaces two Leech roots by four points, at no cost in the sparse or octad layers. Unlike the unscaled carrier, this is a positive individual replacement.

For **two** full packets, any choice of their two planar orthonormal frames has largest cross absolute tail cosine at least `1/sqrt(2)`. If their sign bodies have Hamming distance at most 8, their body product is at least `16/3`, so some combined product is at least `16/3 + 16/sqrt(2)>16`, impossible. Every sign body has even weight, so all Hamming distances must be at least 10. Consequently disjoint Hamming balls of radius 4 give at most `floor(2^24/12951)=1295` packets, including arbitrary choices of the two flips. For packets of the same Golay phase, two different two-flip pairs have Hamming distance at most 4, so their two required root deletions cannot be shared within this layer. Roots for different phases are distinct. Hence after adding the whole layer and retaining every other Leech root groups, the total is at most `196560+2*1295=199150`, below [Takhanov 201,212](https://raw.githubusercontent.com/k-nic/KissingNumbers/77f0860bf93a745140e6e25481d3f60773b11441/version2/README.md).

The one-packet gain is useful only as a **mixed-layer exchange**, e.g. if the two long roots were already absent from a separate construction and surviving midpoint tails leave space. Nothing here excludes such mixtures, non-square tail banks, or other scales. The fixed four-tail layer does not justify a full standalone search.

**Mixed-layer follow-up: every previously paid four-tail packet is blocked in the 201,212-point witness, even allowing coupled midpoint deletion.** Use the [Takhanov v0.2 reference](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2), expanded certificate SHA256 `35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec`, Leech array SHA256 `68b3f12fa1d7024c6e3fafd91b3ea616526ccb1299b76c3b6e6e7d53d89ff302`, common squared norm 128. Group the 2,112 already deleted long roots by full signs after toggling the coordinate whose absolute value is 6. This gives 1,068 phases and 1,048 pairs within a phase, exactly all the scaled four-tail packets from this entry whose two root exclusions are already paid. Their proposed bodies are `2 sqrt(2/3) s` with integer signs `s`; each tail is on the rotated square of radius 8.

For any retained antipodal midpoint packet with 24D body `u` and both tail coordinates of magnitude 4, every such square incurs a maximum tail product at least 32. Therefore `s·u >= 20` forces **both** old midpoint rows to go, independently of the rotation. The exact integer dot matrix over the 4,416 unique midpoint bodies finds 1,024 candidates with 43 forced midpoint packets each, and 24 candidates with 132 each. Duplicate each candidate twice on the left of the conflict bipartite graph. An ordinary integral matching matches all 2,096 left copies to distinct old midpoint packets (maximum right degree 43). Restricting that fixed matching to any proposed subset pays at least four distinct old rows per new packet, so even simultaneous choices and shared deletions cannot produce a positive trade. For exact replay, form `(S @ U.T >= 20)`, repeat each row twice and check distinct assigned columns of a bipartite matching; all arithmetic before the threshold is integral. This does not exclude candidates that force fresh Leech deletions or carriers with different body amplitude or incomplete tails.


### 40D: a different choice of whole fibres on the fixed QR48 cut cannot improve the dense layer

Use the exact extended QR48 generator and marked coordinates 0–7 in the [1,139,159-point witness](../verifications/improved/dim40-qr-central-split/). Each prefix in GF(2)^8 has 65,536 sign rows, and projection to forty coordinates is injective (minimum mother-code weight 12). For each 8-bit prefix a, enumerate the nonzero mother words and record d[a], their least projected Hamming weight among words of prefix a. This is the same Gray traversal in the linked verifier: inside the loop set `d[x & 255] = min(d[x & 255], x.bit_count() - (x & 255).bit_count())`, starting from d=40. The resulting frequency of d=5,6,7,8,9,10,11,12 is (1,20,56,71,63,36,8,1). Two full fibres can coexist exactly when d[a XOR b] ≥ 10. The compatible differences include all one- and two-bit differences and exactly eight others (95,125,189,190,215,219,231,250 in decimal).

Translation reduces the whole-fibre search to cliques through prefix zero. Start with [0], append each higher prefix a satisfying `all(d[a ^ b] >= 10 for b in clique)`, and enumerate by increasing length. The counts at sizes 1–9 are (1,44,279,601,630,504,252,72,9), with none of size ten. All nine length-nine cliques containing zero are translates of the original ball B={0,1,2,4,8,16,32,64,128}. Thus 589,824 is the exact maximum in this fixed-cut full-fibre class, not in the entire punctured code.

This also rules out small batches of partial-fibre exchanges even if old deletions can be shared. For each of the 247 prefixes outside B, form its nine-bit mask of old fibres b for which d[a XOR b]<10. The number of outside prefixes with neighbourhood sizes 6,7,8,9 is (85,15,39,108). For each mask J from 0 to 511 count the outside masks contained in J. The smallest size of J with that count greater than |J| is seven (e.g. J=127 contains nine outside masks). Hence every subset of at most seven outside prefixes has a distinct old fibre assigned to each by Hall's theorem. For each compatibility failure, fix a mother word attaining d[a XOR b]. Adding that word translates the entire proposed fibre injectively into the corresponding old fibre with projected distance <10. Therefore any number of new binary rows supported on at most seven new prefixes forces at least as many distinct old binary deletions. The existing split leaves one already missing parent, so at most one net point can be credited to that hole even ignoring every possible new/daughter conflict. Eight or more new prefixes, changing the cut, nonbinary amplitude changes, or a new dense code are not excluded. The 1,139,175 comparison is the previously pinned [Carder release](https://doi.org/10.5281/zenodo.24619144); no record is claimed.


### 27D: replacing the whole Leech long layer with one even-sign bank of fixed amplitude is too small

Use the 24+3 decomposition, with squared norm 32. Keep the 1,104 sparse two-coordinate and 97,152 signed Golay-octad Leech vectors, and replace the entire 98,304-vector long layer. New points have body a*s, for one fixed a≥0 and arbitrary even-parity 24-coordinate sign patterns s, with arbitrary independent tails of squared norm 32−24a²; no predefined orientations, common tail alphabet, or linearity of the sign bank is assumed. The body sign parity may be shifted globally. The replacement alone has at most 106,496 points, so with the two inherited layers the construction has at most **204,752**, below the pinned [Takhanov 210,108 comparison](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). This is separate from the two-flip cost-neutral result, which allows retaining some long vectors but limits carrier distance and amplitude.

For nonzero tails use the 26 directions in R³ obtained by normalizing the nonzero vectors in {-1,0,1}³. Every direction is within strictly 30 degrees of one of these. Indeed, order the absolute coordinates x≥y≥z≥0 and scale them so max(x,(x+y)/sqrt(2),(x+y+z)/sqrt(3))=1. The decreasing vector (1,sqrt(2)−1,sqrt(3)−sqrt(2)) has at least as large a sum of the first j entries for j=1,2,3. Its squared norm therefore majorizes x²+y²+z² (weak majorization for the square function). Its norm squared is 9−2sqrt(2)−2sqrt(6)<33/25<4/3. Assign each point to a covering cap; two tail directions within a cap thus have product strictly above 1/2. If the body signs differ in at most six slots, the raw body dot is at least 12a², and adding the tail dot gives strictly more than 12a²+(32−24a²)/2=16. Hence in one cap the body signs form a binary distance-eight code, using their common parity. Each cap holds at most 4,096 by [the exact binary A(24,8) bound](https://optimization-online.org/wp-content/uploads/2010/05/2625.pdf), even if sign patterns or tail choices are not linear. Zero tails give just one distance-six code instead: a=√(4/3), and distance d requires (4/3)(24−2d)≤16, hence d≥6. Disjoint radius-two Hamming balls give at most floor(2^24/301)=55,738, also below the replacement cap. All counts even ignore incompatibility with the inherited layers. This does not exclude retaining a substantial fraction of old long vectors, mixing amplitudes or sign parities, replacing octads too, or adding a geometrically different midpoint bank.


### 40D: any eight-coordinate QR48 cut permits at most nine complete fibres

This strengthens the fixed-cut result above to **all** eight-coordinate cuts of the same mother code. Each full fibre has 65,536 sign rows by dual distance 12 (any eight coordinate functionals are linearly independent). Nine mutually compatible fibres always exist (one prefix and all eight one-bit changes). A projected distance below ten for a given prefix difference is witnessed exactly by a mother word whose cut restriction has that difference and whose remaining weight is below ten. For nonzero projected patterns of cut weight 3 through 8, the only possible witnessing mother weights are 12 or 16. The exact replay below uses 17,296 words of weight 12 and 535,095 of weight 16.

Weights 3 and 4 are universally excluded. The weight-12 supports are a 5-(48,12,8) design (independently checked in the replay), giving `lambda_3=220, lambda_4=44, lambda_5=8`. A fixed six-set occurs in at most seven weight-12 words, since their other six positions must be disjoint by minimum distance 12. For a required triple and five forbidden coordinates, the Bonferroni lower bound on words avoiding all forbidden coordinates is `220−5*44+10*8−10*7=10`. For a required four-set and four forbidden coordinates, the union bound gives `44−4*8=12`.

The other reductions exploit the projective action of PSL(2,47) on the 48 coordinates. The replay verifies invariance under translation and inversion on the linear basis. These generate PSL(2,47); by the sharp 3-transitivity of PGL(2,47), any unordered triple (including with one distinguished member) maps to the canonical triple infinity,0,1. Indeed, interchanging the two nondistinguished positions switches projective determinant square class since −1 is nonsquare mod 47.

- For cut weight 7, canonicalize the forbidden coordinate and two required positions. Weight-12 or weight-16 words avoiding infinity and including 0,1 cover **all 1,221,759** remaining five-sets. Thus no difference of weight 7 is compatible.
- For cut weight 8, canonicalize three required coordinates. Weight-12 or weight-16 words including them cover **all 1,221,759** remaining five-sets. No weight 8 is compatible.
- For cut weight 5, fix all three forbidden coordinates. Exactly **423 of 1,221,759** five-sets have no weight-12 witness; these produce all cuts with any compatible weight-5 pattern, after symmetry. Reconstruct the exact graph for each cut using the full list of minimum words (weight 16 cannot obstruct differences of weight 5 or 6). Clique search through prefix zero gives size **9 in all 423 cases**.

For the other cuts the only allowed nonzero distances are 1, 2 and possibly 6. In a mixed-parity clique every cross pair is at distance 1. If both parity sides have two vertices, two distinct same-parity vertices have at most two common distance-one neighbors, so both sides have size at most two. If one side is singleton, the other has at most eight neighbors. In a single-parity clique translate one vertex to zero; its other vertices have weight 2 or 6. Identify each with its size-two support, complementing a weight-six word. The supports are distinct (a complementary duplicate would differ in eight coordinates) and pairwise intersect (disjoint supports would differ in four coordinates regardless of complementing). There are at most seven such supports in an eight-set, by the elementary star-or-triangle structure of pairwise-intersecting two-sets. Single-parity cliques thus have size at most eight.

So changing the puncture alone cannot lift the 589,824-point complete dense layer. This does not exclude nonlinear subsets of more than nine partial fibres, a different mother code, an amplitude change, or a coupled dense/sparse exchange. It is not a kissing-number SOTA. Run the exact enumerator below with `g++ -O3 -std=c++17 verify.cpp -o verify && ./verify` (assertions enabled); observed output: three coverage counts `1221336,1221759,1221759`, design verified on `1712304` five-sets, and `max clique 9: 423 exceptional cuts`.

```cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using U=uint64_t;
constexpr U anchor=(1ULL<<47)|3;
std::array<U,48> basis{};
int high(U v){return 63-__builtin_clzll(v);}
int pop(U v){return __builtin_popcountll(v);}
int inv(int a){for(int j=1;j<47;j++)if(a*j%47==1)return j;return 0;}
U perm(U v,bool s){
    U r=0;
    for(int i=0;i<48;i++)if(v>>i&1){
        int j = s ? (i==47 ? 0 : (i==0 ? 47 : 47-inv(i))) : (i==47 ? 47 : (i+1)%47);
        r|=1ULL<<j;
    }
    return r;
}
int main(){
    U R=0,mask=(1ULL<<47)-1;
    for(int t=1;t<47;t++)R|=1ULL<<(t*t%47);
    assert(pop(R)==23);
    for(int j=0;j<47;j++){
        U v=(((R<<j)|(R>>(47-j)))&mask)|(1ULL<<47);
        while(v){int k=high(v);if(!basis[k]){basis[k]=v;break;}v^=basis[k];}
    }
    auto inside=[](U v){while(v){auto c=basis[high(v)];if(!c)return false;v^=c;}return true;};
    std::vector<U> g;
    for(U v:basis)if(v){g.push_back(v);assert(inside(perm(v,0))&&inside(perm(v,1)));}
    assert(g.size()==24);
    for(U v:g)for(U w:g)assert(pop(v&w)%2==0);
    std::array<std::array<unsigned,6>,49> C{};
    for(int x=0;x<49;x++){C[x][0]=1;for(int y=1;x&&y<=5;y++)C[x][y]=C[x-1][y-1]+C[x-1][y];}
    std::array<unsigned,3> witness{},counts{};
    std::vector<unsigned char> mark(C[45][5]);
    std::array<unsigned,49> words{};
    std::vector<U> w12;
    U v=0;
    for(unsigned z=1;z<(1u<<24);z++){
        v^=g[__builtin_ctz(z)];
        auto w=pop(v);words[w]++;if(w==12)w12.push_back(v);
        if(w!=12&&w!=16)continue;
        int c=-1;
        switch(v&anchor){
        case 0: if(w==12)c=0; break; // weight 5 on cut; three fixed forbidden
        case 3: c=1; break; // weight 7 on cut; 0,1 required and infinity forbidden
        case anchor: c=2; break; // weight 8; all three anchors required
        }
        if(c<0)continue;
        witness[c]++;
        U u=(v>>2)&((1ULL<<45)-1);
        std::vector<int> s;
        while(u){s.push_back(__builtin_ctzll(u));u&=u-1;}
        int n=s.size();
        for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)for(int j=b+1;j<n;j++)
          for(int k=j+1;k<n;k++)for(int h=k+1;h<n;h++){
            unsigned i=s[a]+C[s[b]][2]+C[s[j]][3]+C[s[k]][4]+C[s[h]][5];
            mark[i]|=1u<<c;
          }
    }
    for(int i=1;i<12;i++)assert(words[i]==0);
    assert(words[12]==17296&&words[16]==535095);
    for(auto m:mark)for(int c=0;c<3;c++)counts[c]+=bool(m&(1<<c));
    std::cout << "total: "<<mark.size()<<"\n";
    for(int c=0;c<3;c++)std::cout << "case "<<c<<": "<<witness[c]<<" parent words, "<<counts[c]<<" covered\n";
    assert(counts[0]==1221336&&counts[1]==mark.size()&&counts[2]==mark.size());
    std::vector<unsigned char> design(C[48][5]);
    for(U word:w12) {
        int coords[12],n=0;
        while(word){coords[n++]=__builtin_ctzll(word);word&=word-1;}
        assert(n==12);
        for(int a=0;a<12;a++)for(int b=a+1;b<12;b++)for(int j=b+1;j<12;j++)
        for(int k=j+1;k<12;k++)for(int h=k+1;h<12;h++){
            unsigned i=coords[a]+C[coords[b]][2]+C[coords[j]][3]+C[coords[k]][4]+C[coords[h]][5];
            assert(design[i]<8);
            design[i]++;
        }
    }
    assert(std::all_of(design.begin(),design.end(),[](auto n){return n==8;}));
    std::cout<<"weight-12 5-design checked on "<<design.size()<<" subsets\n";
    std::array<unsigned,257> histogram{};
    unsigned cuts=0;
    for(int a=0;a<45;a++)for(int b=a+1;b<45;b++)for(int j=b+1;j<45;j++)
    for(int k=j+1;k<45;k++)for(int h=k+1;h<45;h++){
        const unsigned id=a+C[b][2]+C[j][3]+C[k][4]+C[h][5];
        if(mark[id]&1)continue;
        cuts++;
        int coord[]={0,1,a+2,b+2,j+2,k+2,h+2,47};
        std::array<bool,256> seen{};
        for(U word:w12){
            unsigned mask=0;
            for(int t=0;t<8;t++)mask|=((word>>coord[t])&1)<<t;
            seen[mask]=true;
        }
        auto legal=[&](unsigned m){int w=pop(m);return w==1||w==2||((w==5||w==6)&&!seen[m]);};
        std::vector<unsigned> candidates;
        for(unsigned t=1;t<256;t++)if(legal(t))candidates.push_back(t);
        unsigned best=1;
        auto rec=[&](auto& self,unsigned depth,const std::vector<unsigned>& A)->void{
            best=std::max(best,depth);
            for(unsigned i=0;i<A.size()&&depth+A.size()-i>best;i++){
                std::vector<unsigned> B;
                for(unsigned j=i+1;j<A.size();j++)if(legal(A[i]^A[j]))B.push_back(A[j]);
                self(self,depth+1,B);
            }
        };
        rec(rec,1,candidates);
        if(best>9) {
            std::cout<<"NEW CUT:";
            for(int x:coord)std::cout<<" "<<x;
            std::cout<<" best "<<best<<"\n";
        }
        histogram[best]++;
    }
    assert(cuts==423&&histogram[9]==423);
    for(unsigned i=0;i<histogram.size();i++)if(histogram[i]){
        std::cout<<"max clique "<<i<<": "<<histogram[i]<<" exceptional cuts\n";
    }
}
```


### 40D: a different quadratic-residue mother code still cannot replace the dense layer

The extended QR42 binary [42,21,10] code (see [the shortening construction](https://www.codetables.de/BKLC/BKLC.php?q=2&n=40&k=19)) is a genuinely different candidate carrier from QR48. Puncture any two coordinates, keep the full [40,21] punctured set of sign vectors as candidates, and admit any nonlinear subset of mutual Hamming distance at least ten, not just full fibres. Its optimum is exactly **524,288**, below the QR48 dense layer's 589,824 even before mixed geometric constraints.

For every pair of puncture positions i,j there exist two weight-ten mother words x,y meeting in five coordinates, with i in x minus y and j in y minus x (or vice versa). Enumerating weight-ten support pairs checks this on all 861 cuts. The four words {0,x,y,x+y} form a subgroup with all three nonzero distances (weights) equal to ten in the mother and at most nine after puncturing (cut patterns 10,01,11). Thus every translated coset of this four-point subgroup contains at most one chosen point, giving 2^21/4. The known shortening (set both punctured coordinates zero) attains 2^19; distinct cut coordinates define independent functionals, since their restrictions to the displayed subgroup are independent. Projection itself is injective by the mother minimum distance. Keeping the same Smart octads and signed roots, the resulting total is at most 1,073,584 versus [Carder's pinned 1,139,175](https://doi.org/10.5281/zenodo.24619144).

More generally, any binary **linear** length-forty carrier of dimension 20 that has even one nonzero word of weight below ten has a perfect matching of forbidden pairs (translate by that word). No arbitrary nonlinear subset inside such a carrier can exceed 2^19. Hence a [40,20,9] carrier is not a plausible near-term dense-layer replacement even when postprocessing is nonlinear; a [40,20,10] construction would be different and is not supplied by this note. Carriers of dimension at least 21 other than QR42, unions of different carriers, and changes of amplitudes remain open.

```python
# Exact replay: residue-shift generator, append the all-one extension, then Gray traverse.
from itertools import combinations
p = 41
R = sum(1 << x for x in {i*i % p for i in range(1, p)})
mask = (1 << p)-1
B = {}
for v in [((R << j) | (R >> (p-j))) & mask for j in range(p)] + [(1 << 42)-1]:
    while v:
        k = v.bit_length()-1
        if k not in B:
            B[k] = v
            break
        v ^= B[k]
G = list(B.values())
assert len(G) == 21
w = 0
W = []
for i in range(1, 1 << 21):
    w ^= G[(i & -i).bit_length()-1]
    d = w.bit_count()
    assert d >= 10
    if d == 10:
        W.append(w)
assert len(W) == 1722
def support(w):
    while w:
        z = w & -w
        yield z
        w ^= z
seen = set()
for x,y in combinations(W,2):
    if (x & y).bit_count() != 5:
        continue
    for i in support(x & ~y):
        for j in support(y & ~x):
            seen.add(i | j)
    if len(seen) == 861:
        break
assert len(seen) == 42*41//2
```

### 34D: arbitrary shared coordinate amplitudes do not rescue the Grassl dense bank

Continue with the [34,18,8] code obtained by shortening Grassl's displayed [38,22,8] at its last four positions, as in the earlier fixed-erasure entry. This time all 34 amplitudes are real, arbitrary nonnegative, and shared across the bank; arbitrary affine offsets and nonlinear subsets of codewords are allowed. The normalized squared amplitudes are `w_i >= 0` with `sum(w_i) = 1`. Two sign rows with XOR support `D` require `sum(w_i for i in D) >= 1/4`.

The 32 codewords and positive integer multiplicities below form an exact balanced fractional cover of the coordinates: each word weighs eight, the total multiplicity is 1105, and each coordinate occurs with total multiplicity 260. Thus at least one of these words has weighted support at most `260/1105 = 4/17 < 1/4`, for every amplitude vector. Translation by that word partitions the full affine carrier into disjoint incompatible pairs. No nonlinear subset can have more than **131,072** rows. The earlier last-two erasure bank attains this with zero amplitudes allowed. Keeping the rest of the 391,004 stock fixed therefore cannot beat [Carder's 391,008](https://doi.org/10.5281/zenodo.24619144) by this dense-layer replacement. This does not limit independent amplitude vectors per coset/row, a different code, or a coupled redesign of the octad layer.

Exact replay (bits indexed from zero; `G` is the binary basis after shortening; the solver used to find the balanced combination is not needed to verify it):

```python
G = [15737028626,1442840622,14506033219,2627764352,1509982469,15311307277,14596211712,2896168967,16106164233,17022590990,916471816,16081059844,3196223499,13396869135,13223100420,16310599695,3328213003,4278190080]
W = [[1442840622,38],[16106128992,30],[3855,22],[15579750432,17],[12884945164,51],[12884929072,17],[245866,19],[218627,43],[1611235409,41],[168435920,52],[111935776,49],[14504953864,44],[3180724,21],[3150125,15],[808465152,41],[1351630869,15],[403996753,17],[171246596,43],[12895028224,64],[213909594,29],[12599885,5],[339843073,47],[406932608,15],[1111624976,28],[2219073666,82],[2835349713,40],[855642756,50],[3382722568,37],[1761628226,27],[13172281856,37],[84217345,15],[2169372960,54]]
C = [0]
for g in G:
    C += [v ^ g for v in C]
C = set(C)
assert len(C) == 1 << 18
assert all(v in C and v.bit_count() == 8 and n > 0 for v,n in W)
assert sum(n for v,n in W) == 1105
assert all(sum(n for v,n in W if v >> i & 1) == 260 for i in range(34))
assert 4 * 260 < 1105
```

### 26D: replacing complete midpoint fibres by three or four equal-radius tails costs more than it adds

Pin [Takhanov v0.2's 201,212 certificate](https://github.com/k-nic/KissingNumbers/blob/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d26_certificate.npz), SHA-256 `35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec`. Keep the four poles with tails `(±8,±8)` and squared norm 128. For any of the 4,416 old midpoint body directions, replace its two lifts by at least three new lifts with one equal common body vector and one equal tail radius, with scale and angles arbitrary for each body direction independently. Other old points may be deleted but not moved.

The poles give `|x|+|y| <= 8` for every new tail, so its radius rho is at most 8. Pairwise minimum tail angle is at least 120 degrees if rho is at most sqrt(128/3), and three require rho at least sqrt(128/3). Below 8, tail directions are in four cardinal arcs of halfwidth phi in (0,15 degrees], with `64/rho^2 = 1+sin(2phi)`. The minimum mutual angle is `90 degrees+2phi`. Therefore the three directions need three different arcs, including two adjacent gaps at the common middle arc. Attaining the required angle in each forces opposite extremes of that middle arc, a contradiction. At rho=8 there are at most four, all cardinal. The body then has squared norm 64, so it is the old body scaled by sqrt(2/3). Any two selected bodies use at least three directions each from the same four signed axes. They share at least one signed direction, hence their oriented bodies have nonpositive dot.

Against any old midpoint pair of body w (opposite tails of form (±4,±4)), either choice of tail sign on w has tail dot 32 with at least one of the at least three new cardinal directions. Thus if the raw dot between old body v and w is at least 40 (equivalently sqrt(2/3) times the raw dot is greater than 32), both old points must be deleted. In particular every new body deletes its own old pair. Define N(v) as the nonself set of old bodies w with raw dot at least 40. Every active new body gives charge 1 split equally over N(v); none of these old bodies can themselves be selected since the selected bodies have nonpositive dots. For each old w, at most five of its neighbors can be mutually nonpositive, since their sum has squared norm at most 96k and dot with w at least 40k. Exhaust all such neighbor subsets: maximum old-body charge is exactly 2/3. Therefore k upgrades force deleting at least k own pairs and 3k/2 additional distinct pairs, against adding at most 4k points. Equal-radius three/four-fold upgrades necessarily lose points regardless of other layers. Unequal radii within one body direction and coordinated motion of the body directions, poles or non-upgraded lifts are outside this conclusion.

```python
# Run with the certificate path; integer dots are exact in binary32 (24*8*8 < 2**24).
import hashlib, sys, numpy as np
from pathlib import Path
C = Path(sys.argv[1])
assert hashlib.sha256(C.read_bytes()).hexdigest() == "35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec"
A = np.load(C); V = A['added_integer']; B = V[A['midpoint_rows']]
assert set(map(tuple,V[(V[:,:24]==0).all(1),24:])) == {(-8,-8),(-8,8),(8,-8),(8,8)}
assert np.all(abs(B[:,24:]) == 4)
U,c = np.unique(B[:,:24],axis=0,return_counts=True)
assert len(U)==4416 and np.all(c==2) and np.max(abs(U))<=8
Z = U.astype('float32'); G = Z @ Z.T
assert np.all(G.diagonal()==96)
N = [[i for i in np.flatnonzero(row>=40) if j!=i] for j,row in enumerate(G)]
assert sorted(set(map(len,N))) == [2,6,8,42]
best=0
def visit(L,score,k):
    global best
    best=max(best,score)
    if k==5:return
    for j,i in enumerate(L):
        w=168//len(N[i])
        if score+w*min(5-k,len(L)-j)<=best:break
        visit([l for l in L[j+1:] if G[i,l]<=0],score+w,k+1)
for L in N:
    visit(sorted(L,key=lambda i:len(N[i])),0,0)
assert best == 112 # 112/168 = 2/3
```

### 27D: a joint pole/sign-bank gate, and an exact mixed-bank fixture

Use squared norm 32, the full ordinary Leech shell in 24 coordinates, and the 12 pure tail poles `4(±1,±1,0)` and permutations in the remaining three. No additional point with full body `a*s` (all 24 body absolute coordinates equal, any real a≥0, either sign parity) can coexist with both layers, even allowing an arbitrary real tail. To verify this, take the nearest extended Golay phase c to s. Puncturing gives the perfect [23,12,7] code: radius-three Hamming balls pack and have total size 4096*(1+23+253+1771)=2^23. Thus d(s,c)≤4 after restoring one coordinate. For nonzero d, choose the exceptional coordinate of the long Leech vector to be one at which s differs from c; its product with s is 24−2d+4≥20. At d=0 any exceptional coordinate gives 20. Retaining those vectors forces a≤4/5. The tail has squared length at least 32−24*(4/5)^2=416/25>16. If x≥y≥z are its sorted absolute coordinates, then x+y≥sqrt(x²+y²+z²) by 2xy≥z². Some pole therefore has product 4(x+y)>16, a contradiction. This is separate from the earlier single-amplitude bound replacing all long roots: here all Leech roots are kept and each inserted point could have a different amplitude, but the original pure tail poles are essential.

The pole omission is a genuine constructive lever, not an impossibility in a larger mixed problem. With all Leech roots still kept, replace the 12 poles by 48 points as follows. Generate the 4096 extended Golay masks by the 12 shifts of the cyclic polynomial x^11+x^9+x^7+x^6+x^5+x+1 and extend to even parity at bit 23. The three disjoint octad masks 8391395, 221468, 8164352 partition the coordinates. Their complements with zero are the two-dimensional subcode H. Use the first 12 distinct cosets of H when traversing the 12-bit generator coefficients in increasing integer order, and XOR all words with 15. To the four bodies (4/5)s in each coset assign the same tail (sqrt(208)/5)t for one of the 12 vectors t having one zero and other entries ±1, different direction per coset. Each sign word is exactly distance four from the Golay code (its difference with a codeword is a fixed word of weight four and the code minimum distance is eight). Thus long Leech dots are ≤16; sparse and octad Leech dots are at most 32/5 and 64/5 respectively. Within a coset body signs differ in 16 positions; between distinct cosets they differ in at least 8 and tail products of unscaled t are ≤1. Using numerator `16*(24−2*d)+208*(t dot t')` over 25 yields max 336/25 for all 1,128 added pairs in exact replay. A given added point violates precisely its corresponding old pole, as t dot t'≤1 for other poles and 4*sqrt(208)/5<16<8*sqrt(208)/5. So the isolated mixed upgrade is +36 over Leech plus 12 poles, giving only 196,608; its coexistence with a large midpoint layer is not shown and it is not competitive on its own. Comparator [Takhanov 210,108](https://github.com/k-nic/KissingNumbers/blob/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1/README.md).

**Full single-coset packet bank cannot pay for the actual incumbent, even with shared removals (12:00 UTC).** Use the same amplitude `4/5`, the full sign coset `C XOR 15` (all 4,096 words), and all 12 tail directions above, with assignments and subsets now arbitrary instead of fixing the 48-point fixture. There are 49,152 possible rows. A single tail direction admits at most four mutually compatible bodies: within that direction the dot is `32−(32/25)d`, so integer distance at least 13 is required, and the only nonzero Golay weights are 8, 12, 16, 24. Minimum distance 16 in length 24 gives at most four by the Plotkin bound (sum unordered distances ≤24k²/4, ≥16k(k−1)/2). Thus there can be at most 48 new rows in any legal assignment.

Against Takhanov's pinned d27_certificate.npz (SHA-256 `8b704bb49503e3a4f6ad6b567690a7a2a9abfb30600f453313eb0510e6d29a94`), every one of the 49,152 rows individually blocks **at least 90** nonpole additions among the 26,784 nonpole rows. Exact replay: doubled norm-128 space gives numerator `8D+2 sqrt(208) T` over 5, where D is the sign word's product with the old 24-coordinate body and T is the integer tail direction's product with the old tail. For U=320−8D, the strict conflict test is `T>0 and (U<0 or 832*T*T>U*U)`, or `T==0 and U<0`, or `T<0 and U<0 and 832*T*T<U*U`. The float32 integer body dot kernel is exact (`|partial sum|≤192`); the minimizer is independently replayed in direct integer products. Traverse signs by the preceding generator and tails in lexicographic order, exclude the 12 pure poles from the conflict count. Minimums by tail: `[90,203,90,200,97,200,200,97,200,90,203,90]`; maximum 447, median 328.5. A minimum is attained by mask 8763117 and tail (-1,-1,0). Any nonempty subset therefore removes at least 90 old nonpole points even if all losses are shared; it adds at most 48. This rules out a net improvement to the intact 210,108 stock through this fixed single coset and 12 directions, allowing arbitrary simultaneous incumbent deletions but no outside additions nor changes to retained vectors. Other deep cosets, changed tails, and a new joint midpoint/dense carrier are not ruled out.

### 40D: a direct full-bank lift of the 39D orthoplex carrier has too few rows

Pin the binary [36,16,10] generator used in the [834,460-point 39D orthoplex construction](../verifications/improved/dim39-binary-orthoplex-cosets-834460/verify.cjs). In 40D allow any set of full affine cosets of this generator, each with a separate arbitrary constant head in R^4 of arbitrary length, one common nonzero body amplitude (scale to coordinate magnitudes two), and normalize each bank by its own norm. This is not a restriction to orthoplex orientations. Each bank contains a pair at binary distance 10, so within-bank validity requires `64+||head||²≤(144+||head||²)/2`, i.e. `||head||²≤16`.

Compute all minimum coset weights by breadth-first search in the 20-bit quotient, with edges given by the syndrome of each unit coordinate. Exact population by distance 0..8: `[1,36,630,7140,58905,299858,462971,217254,1781]`. Two independent pivot choices (highest and lowest leading bit) give the same result. For replay, xor-eliminate the pinned 16 generator rows, take the 20 bits remaining after reducing each unit vector, and run BFS from 0 on all XOR edges, counting levels. Maximum coset distance is 8. Therefore every two banks have some pair with body dot at least 80, while half the product of their norms is at most 80, and their heads must have nonpositive dot. If one head is zero, no second bank can coexist (the pair threshold would be strictly below 80). Otherwise the normalized heads form a nonpositive-dot code on S³, at most eight by the orthoplex bound. Two copies of the same coset also cannot coexist (distance zero, head dot at least −16). Dense total at most 524,288, already 65,536 below the fixed 40D QR stock, even before checking its sparse interface. In particular with the same non-dense stock the lift cannot beat [Carder's 1,139,175](https://doi.org/10.5281/zenodo.24619144). This does not rule out a different body code, partial cosets, head vectors that change within a coset, or a coupled increase in the sparse layer.

As a separate code-side check, its 661 words of weight 10 span dimension 16 and the equations `ell(w)=1` for all 661 are inconsistent by XOR elimination. Thus every codimension-one subcode still contains a weight-10 word (and any of its full affine banks retains the within-bank norm cap). This latter statement does not bound the new quotient radius for those subcodes.

### 40D: shortening any four QR42 coordinates does not give a competitive flat-head bank

Use any four-coordinate shortening of the binary extended QR42 [42,21,10] mother in the earlier two-puncture entry. In the 38 retained real coordinates use magnitude two; attach a separately arbitrary constant 2D real head per full affine coset and normalize each bank by its own length. All `binom(42,4)=111930` shortenings have dimension 17 and minimum 10. For min-distance equality, the mother has 1,722 weight-ten words by Gray enumeration, and its verified transitive coordinate action puts 410 through each coordinate. Four marked positions cannot meet them all since 4*410<1722. The exact quotient breadth-first enumeration then gives **covering radius nine**, with exactly four cosets at nine, for **every** shortening.

Replay: generate mother by cyclic shifts of the residue mask mod 41 and the all-one extension, as earlier. Verify translation (i↦i+1) and inversion (i↦-1/i), with the standard infinity conventions, preserve the code by reducing the permuted generator rows. Run these two permutations on all four-subset masks. Canonical tuples, orbit sizes, and the number of distance-eight cosets in their quotient census are `(0,1,2,3):17220,30639; (0,1,2,4):17220,30795; (0,1,2,5):17220,30469; (0,1,2,6):17220,30823; (0,1,2,10):8610,31175; (0,1,2,12):17220,31331; (0,1,2,15):4305,32083; (0,1,3,4):8610,30329; (0,1,3,17):4305,31280`. For each rep, intersect the code successively with the four zero-coordinate hyperplanes via XOR elimination, use the other 21 nonpivot coordinates to represent the syndrome quotient after deleting the cuts, and run BFS on all XOR edges from the 38 unit-coordinate syndromes. All 2,097,152 syndromes are reached, none beyond distance nine. Independent direct 21-bit quotient checks agree on cuts (0,1,2,41), (0,1,3,41) and (0,1,6,41), including full histograms.

With a constant head of squared length A, a distance-ten pair in one bank gives `72+A≤(152+A)/2`, forcing A≤8. Between any two cosets some pair has Hamming distance ≤9, so its body dot is ≥80 and half the product of their norms is ≤80. Nonzero heads must therefore form a nonpositive-dot code on S¹, at most four; a zero head permits no second bank. This gives at most **524,288 dense points**, short of the existing 589,824 even before mixed compatibility or Carder's 40D comparator. It differs from the earlier two-puncture nonlinear-subset gate: here the base is a *shortening*, the head geometry is continuous, and the outside cosets need not sit inside the mother. It does not cover partial cosets, changing head per body, or swapping the sparse layer.

### 26D: all large-body additions with the full Leech equator use disjoint pockets

Keep all 196,560 normalized minimal Leech roots. Write any additional unit point as $(b,t)$ in 24+2 coordinates, in the Leech normalization with minimum squared norm 4. Then $b$ belongs to half of the polar contact polytope. The vertex classification of [Dutour Sikirić, Schürmann and Vallentin, §§2–3](https://arxiv.org/abs/0906.1427) gives one exceptional orbit $w=v/3$, where $v$ has norm squared 6; all its other vertices have norm at most $3/4$. Thus every $b$ with $\|b\|>3/4$ has a pocket $w$ satisfying $b\cdot w\geq\|b\|^2$, by maximizing the functional $b$ over the polytope. It is unique: distinct $w,w'$ have squared distance at least $4/9$, so their midpoint has squared norm at most $5/9<(3/4)^2$. Moreover $\|b-w\|^2\leq 2/3-\|b\|^2$.

For two bodies assigned to one pocket, write $u=\|b\|^2,v=\|b'\|^2$. The parallel product is at least $3uv/2$, and each orthogonal component has squared norm at most $45/512$ since $u(1-3u/2)$ decreases from $45/512$ on $[9/16,2/3]$. If the two transverse directions had cosine at least $c=29/112$, their full dot would be at least $3uv/2-45/512+c\sqrt{(1-u)(1-v)}$. This function increases strictly in both variables on the rectangle (the first derivative is at least $27/32-c\sqrt{21/16}/2>0$) and equals $1/2$ at the lower corner. Hence tail directions in one pocket have angular separation greater than 72 degrees, and **at most four** such additions fit per pocket, with completely arbitrary admissible radii and angles. This does not control the number of jointly usable pockets or the lower-body band. An exact integer scan of [Takhanov v0.2](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2) gives 8,832 midpoint rows at body norm squared $96/128=3/4>2/3$; he deletes roots and is outside this scope. No record claim.

### 27D: jointly mixing the entire norm-six and norm-eight Leech carriers still misses the record

Keep the full 196,560-point minimal Leech shell in the equator. For each additional point independently choose either body $v/3$ with $\|v\|^2=6$ or body $v/4$ with $\|v\|^2=8$, and any transverse direction in $\mathbb R^3$, with lengths respectively $1/\sqrt3$ and $1/\sqrt2$. Bodies can repeat, and tails, shells and directions may be freely mixed. The minimum lattice norm makes both radii automatically safe against the full equator.

For same-shell pairs write $q=v\cdot w$; the integral values are $-6,-4,\ldots,4,6$ and $-8,-6,\ldots,6,8$, respectively, by applying the minimum-norm condition to the sum and difference when nonzero. The corresponding cap for the transverse cosine is $3/2-q/3$ and $1-q/8$. For different shells $q\in[-5,5]\cap\mathbb Z$, the normalized body dot is $q/\sqrt{48}$, and the cosine cap is $(6-q)\sqrt6/12$.

Instead of adding shell-wise bounds, the [exact joint verifier](mixed-norm6-norm8-leech-27d/verify.py) certifies a single positive kernel using shell-indexed two-by-two positive semidefinite coefficients multiplying products of the normalized 24D and 3D Gegenbauer polynomials. The constant coefficient is the all-ones matrix. All off-diagonal signs are checked on their entire continuous intervals by rational Bernstein subdivision; the mixed algebraic endpoints are safely rounded out and the body argument is covered by the Markov derivative bound. Positivity gives $M^2\le\sum_i F_{ii}(1,1)$ for $M$ additions, since every off-diagonal contribution is nonpositive. Both diagonal values are at most $132212982600709/10^{10}$, so **at most 13,221 additions** fit even with these two carriers mixed. The resulting total is at most **209,781**, 327 under Takhanov's 210,108. This is not a bound for further shells, variable body amplitudes, or deleting any equatorial roots. No record claim.

### 33D: pairwise distance moments cannot decide the moving one-erasure bank

The [one-erasure reduction above](#33d-dense-one-erasure-and-full-sign-banks-need-a-whole-layer-rebuild) asks for at least 131,093 disjoint edges of the binary 33-cube with inter-edge minimum endpoint distance eight, to pass Carder's comparator while retaining the existing sparse bank. I tested the full two-point distance relaxation with equal vs different erased directions separated. At protected distance $h$, the four inter-edge endpoint distances are $(h,h,h+1,h+1)$ for equal directions and $(h,h+1,h+1,h+2)$ for different ones. One can add positive-semidefinite character blocks that distinguish different erased directions.

This does not make the pair screen strong enough: the following **exact fictitious** code-distance distribution places all mass in one erased direction and satisfies all of its 32-cube Krawtchouk inequalities. Its 33-cube endpoint distribution is the convolution with $(1,1)$, so also satisfies all endpoint inequalities and any direction-resolving two-point character blocks (the sole nonzero diagonal block is the 32-cube one; all inter-direction entries vanish). The allowed total is $58064896/165>351908$, far above the decision threshold. This is a feasible moment vector, **not** a code or a claim that the actual bank cannot improve.

```python
from fractions import Fraction as F
from math import comb
a = {0:F(1),8:F(8497,3),10:F(35024,5),12:F(7215782,165),
     14:F(2281792,33),16:F(5761841,55),18:F(2456032,33),
     20:F(6173972,165),22:F(162752,15),24:F(1549),
     26:F(560,3),28:F(10,3)}
def K(n,k,h):
    return sum((-1)**i*comb(h,i)*comb(n-h,k-i)
               for i in range(max(0,k-n+h),min(k,h)+1))
p = [sum(x*K(32,k,h) for h,x in a.items()) for k in range(33)]
e = {j:sum(a.get(h,F(0)) for h in (j,j-1)) for j in range(34)}
assert min(p) >= 0 and sum(a.values()) == F(58064896,165)
assert [sum(x*K(33,k,h) for h,x in e.items()) for k in range(34)] == [2*x for x in p]+[0]
```

### 34D: antipodal ternary planes with two fixed pairings cannot keep the incumbent octads

Replace the entire dense layer by arbitrary subsets of two antipodal palettes in 17 orthogonal coordinate planes, each using the three unit vectors at angles 0, 120 and 240 degrees, or their negatives (one palette per whole word). Keep all 2,013 signed octad supports in the [391,004 construction](../verifications/improved/dim34-octad-switches/). Test the two fixed ordered pairings `(2i,2i+1)` and `(i,17+i)`, for `0 <= i < 17`. All 131,072 absolute-value patterns per palette are scanned, including non-affine subsets. Only two absolute-value masks can survive the conservative octad test in either pairing, with respectively 16 and 17 binary choices in their nonfixed planes. In one palette and one such mask, two words differing in `h` of those choices have squared distance `3h`; their squared norm is 17, so `h >= 6`. The two-radius Hamming packing bound caps the two palettes together at **2,658** points, irrespective of how masks or palettes are coupled. The retained sparse stock has 259,932 points, so exceeding Carder's 391,008 would require 131,077 dense points. No claim for other phase rotations, unequal amplitudes, coordinate pairings, or a coupled replacement of sparse stock.

Exact replay from repository root (requires NumPy). For an octad supported on eight coordinates, the best even-parity signed dot is at least the sum of magnitudes minus twice their minimum, since at most one sign needs to flip. A valid dot at these scales is at most `sqrt(34)`. The rational bounds below make the discard conservative.

```python
from pathlib import Path
from math import comb
import json
import numpy as np
root = Path("verifications/improved")
S = json.loads((root / "dim32-35-signed-layers/rotated34/certificate.json").read_text())["full_even_supports"]
for i, old, new in json.loads((root / "dim34-octad-switches/witness.json").read_text())["octads"]:
    assert S[i] == sum(1 << k for k in old)
    S[i] = sum(1 << k for k in new)
supports = [[i for i in range(34) if w >> i & 1] for w in S]
assert len(S) == len(set(S)) == 2013 and set(map(len, supports)) == {8}
assert 8660**2 < 75_000_000 < 8661**2 and 58310**2 > 34*10**8
for pairs in ([(2*i, 2*i+1) for i in range(17)], [(i, 17+i) for i in range(17)]):
    rows = np.arange(1 << 17, dtype=np.int32)
    a = np.zeros((len(rows), 34), dtype=np.int16)
    for i, (x, y) in enumerate(pairs):
        bit = (rows >> i) & 1
        a[:, x], a[:, y] = 10000-5000*bit, 8660*bit
    for support in supports:
        t = a[rows[:, None], support]
        m = t.min(axis=1)
        rows = rows[t.sum(axis=1)-2*(m+(m == 8660)) <= 58310]
    bits = sorted(int(i).bit_count() for i in rows)
    assert bits == [16, 17]
    assert 2*sum((1<<k)//(1+k+comb(k,2)) for k in bits) == 2658
```

### 26D: simultaneously mixing regular radial two-, three-, and four-daughter packets falls short

Start with the 196,560 Leech kissing points in the 24D equator. For any chosen subset of distinct oriented roots, replace each root by either two antipodal tail directions at body norm squared 3/4, three regular tail directions at body norm squared 2/3, or four square tail directions at body norm squared 1/2. All packet orientations are arbitrary and may differ by root. Keep or delete remaining equatorial rows as desired; allow all possible pure 2D poles. This whole radial-only design has at most **200,398** points, below [Takhanov v0.2's 201,212](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2). Does not include midpoint layers, packets at other radii or nonregular packets.

The Leech off-diagonal body dot products are -1,-1/2,-1/4,0,1/4,1/2; call the final value a contact. For the pair packets, contact roots must have unoriented tail axis separation at least 60 degrees. Three half-open sectors of width 60 degrees partition them into three no-contact sets. For triangle packets, the closest pair of tails has separation at most 60 degrees; for a body contact equality is necessary, so the two offsets differ exactly by 60 degrees modulo 120 degrees. Each connected contact component is bipartite, giving two no-contact sets for all triples. Between a pair and a triangle, the six angular offsets are separated by 60 degrees, so one cross-tail cosine is at least sqrt(3)/2. A body contact would give dot at least 1/(2 sqrt(2)) + 1/4 > 1/2. Thus each one of the three pair color classes can be united with each one of the two triple classes into a no-contact set.

A no-contact Leech set has at most 850 elements. An exact finite alphabet Delsarte polynomial in normalized dimension-24 Gegenbauer polynomials has coefficients (1,24,5083/77,4416/11,27600/77). At -1,-1/2,-1/4,0,1/4 its values are 0,-234/11,0,0,0, and at 1 it equals 9360/11. All nonconstant coefficients are positive. If the largest pair class has b points and the largest triple class has a, then a+b<=850. Counting net gains gives at most 3b+4a<=3400 across those two packet types.

The square offsets are taken modulo 90 degrees. Partition into three half-open sectors of width 30 degrees. Two square packets in one sector with body dot at least 1/4 have total dot at least 1/8+sqrt(3)/4>1/2 on their closest tail pair. All bodies within each sector therefore have nonpositive pairwise dots and number at most 48 by the 24D orthoplex bound. Even using every one of the 144 possible squares without charging cross-type conflicts gives net at most 432. There are at most six pure poles. Thus 196560+3400+432+6=200398.

### 27D: off-ray (7,3,1) Leech tetrahedra, exact cyclic bank and pricing screen

Work in integral squared norm 128, product limit 64. Write a long Leech root in squared norm 32 as a sign phase `s` with its exceptional entry at `i` replaced by `-3 s_i`. For an ordered pair `i != j`, form `y` by replacing two entries of `s` with `-7 s_i,-3 s_j`, leaving the other 22 entries unchanged. The body has squared norm 80. Append one of the parity tetrahedra of cube tails `(±4,±4,±4)` (squared norm 48). This is an off-ray carrier, the sum of two Leech roots of norm 32 and product 8, not a rescaled midpoint of contact roots. Its same-body products are exactly 64; all 12 old D3 poles are allowed. Its only equator blockers are the long root at `(s,i)` and the sparse root with entries `-4s_i,-4s_j` in norm-32 units, both with body product 40 before scaling the equator by two. For another phase at Hamming distance `d>=8`, the unmodified sign dot is `12-2d+16[flip i]+8[flip j]`. The long-root exceptional correction gives at most 32 for exceptional index `i`, at most 24 for `j` or any other index. Octad products are at most `2*(7+3+6)=32` and every other sparse product is at most `4*(7+1)=32`.

For one fixed phase, arrange coordinate indices in a directed even 24-cycle; use the successive ordered pairs and alternate the two parity tetrahedra. Distinct non-adjacent packets have body dot 0; adjacent ones have body dot 32 and max mixed tail dot 16. The construction adds 96 and deletes 48 distinct Leech vectors, obtaining **196,620** including poles. Exact replay reconstructed all 196,560 original roots and checked these counts. There cannot be two full regular tetrahedra at distinct `j` with the same `i` for one phase, even with arbitrary independent orientations: their body dot is 64 and two centered spanning tetrahedra cannot have every cross tail dot nonpositive. This is a genuine small off-ray bank, not a competitive construction by itself.

Pricing against the November internal 210,108-point tie in the native norm-128 coordinates (archive SHA256 `1c32ebf2a62ca5769804600f1350b5d252e6547568f8173e64ecccc022178537`): among the eight ordered pairs with most compatible omitted equator owners, screen all 1,032 admitted phases per pair and both cube tetrahedra. Every pair costs at least **394** deletions in the incumbent non-equatorial stock for any one packet. The eight pairs are zero-based `(4,j)` for `j=1,3,7,8,9,12,13,14`; the best of each was replayed against all incumbent points in exact integer arithmetic; all screen dots used exactly representable small integers. This closes only the specified individual insertion screen, not an arbitrary bank with simultaneous redesign of the incumbent tail layers or other head shapes. Do not repair those same individual insertions; the carrier would require a wholesale joint reassignment.

### 33D: continuous nine-coordinate bank with one fixed marked coordinate

Pin the 370,556 witness as above (1,837 full signed octads, 4,348 explicit points, and the 131,072-point Cheng–Sloane layer on coordinates 0–31). A proposed new whole bank has entries of common absolute value a>0 on any eight coordinates B of 0–31; coordinate 32 has absolute value h>0, with 8a²+h²=32. Signs, B and the ratio t=h/a can all change from word to word. Keep the pinned complete octads and the explicit points.

For each body coordinate i≠0 the four explicit two-axis roots on {i,32} are present. Since every B contains one such i, safety requires h+a≤4, or 0<t≤sqrt(10)−2<6/5. In particular 0<h<3 and a>8/5. A complete octad not using 32 cannot hit B in five or more coordinates; if the intersection is below eight the octad can match all signs, and if it is eight it can match at least seven. A complete octad using 32 cannot hit B in four or more: h+4a>8 for 0<h<3 by squaring 4a=4sqrt(4−h²/8). For intersection eight including 32, the possible parity correction loses at most 2a, still leaving at least 5a+h>8.

An exact bitmask scan of all 10,518,300 choices of B leaves just 18 nine-supports including 32, listed below as unsigned masks. For each of their 512 sign assignments and each explicit old row q, set alpha to the signed q32 and beta to the signed sum of the eight selected body entries. Direct dot testing against q is alpha*t+beta≤sqrt(64+8t²). All 9,216 assignments have a single explicit q with either beta≥9 and alpha≥0, or beta≥8 and alpha≥1. Both clauses imply strict conflict uniformly over 0<t≤sqrt(10)−2. Thus not one new point of this class can be appended without removing at least one pinned point. This does not exclude other marked coordinates, profiles with unequal body magnitudes, or joint replacements. In the equal-amplitude slice t=1 every candidate has 8–32 explicit blockers in the exact scan. A fixed-seed 60-restart whole-bank greedy selection allowing shared deletions did not give a positive net gain; that negative search is not an upper bound on the joint trade.

Exact replay instructions, using the original witness arrays: enumerate sorted eight-combinations of {0,...,31}. Retain masks m=B∪{32} only if popcount(m&s)≤4 for every mask s in supports. Then loop over binary signs in the nine active slots and check the integer alpha,beta clauses above on the sparse array.
```text
4564513040 4564521200 4579135760 4579201040 4580241680 4580249360
4580249840 4580249870 4581101840 4581163280 4581167120 4581167360
4581294320 4581294350 4581297680 4581297920 4581298190 4581298400
```

### 26D: one-sided body-diagonal projection of the 27D midpoint layer is cost-neutral

Use the [Takhanov 210108-point 27D certificate](https://github.com/k-nic/KissingNumbers/blob/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1/certificates/data/d27_certificate.npz) and its stored midpoint rows, with squared norm 128. In the three-dimensional tail, project orthogonally off `(1,1,1)`, then normalize. Allow an arbitrary subset of the midpoint rows with tail sum 0 or 8 (13,248 and 6,624 rows respectively), together with any subset of all 196,560 original Leech roots. Give full credit to all 300 non-midpoint added rows regardless of compatibility. Even with this credit, the upper limit in this restricted construction is 196,860, below 201,213.

Proof / replay for the checked half: order the rows by the original midpoint order within first tail sum 0 and then 8. Enumerate the intact Leech shell in the integer norm-128 convention, in ascending lexicographic order. Build the bipartite graph from rows to shell roots with body dot `s >= 65` for height 0 or `s >= 59` for height 8. These are the exact strict incompatibility tests: the height-`h` projected row has norm squared `128-h^2/3`, and with a root `s>0` the test is `12*s*s > 128*(384-h*h)`. The two row blocks have 26,496 and 5,915,232 edges. A maximum bipartite matching covers all 19,872 rows. Independent verification checked all assigned root indices are distinct and verified the displayed inequality with integer arithmetic for every matching edge. One replay's root-index vector (zero-based, little-endian signed int32) has SHA-256 `a674a38bd42a8a6eb9b75889634608f11f67c4b24f657dc0a6e9b976070e7a23`. Each matched row requires one distinct deletion from the Leech shell, so no subset of these projected midpoint rows can add a net point. Pairs within and across the projected rows need not be charged for this bound. This does not rule out other tilts, overlapping additions from another carrier, or simultaneous projection of both nonzero height signs.

### 40D: two natural dimension-20 Reed--Muller variants cannot replace the dense sign layer

Let the 64 coordinates of binary RM(2,6) be the points of F_2^6. A dense sign layer on 40 coordinates needs Hamming distance at least 10 before any cross-shell checks. Two different exact obstructions apply; this does not exclude arbitrary codimension-two subcodes, nonlinear subcodes, or other carriers.

1. **Affine-invariant dimension-20 subspace, even with arbitrary coordinate amplitudes.** Keep all seven affine functions and a quadratic-part subspace of codimension at most two in the 15-dimensional space of squarefree quadratic parts. For any nonzero linear functional l, the map m -> [l wedge m] modulo the kept quadratic subspace has a kernel of dimension at least four, so it contains some m independent of l. (Here l wedge m is the quadratic part of the product.) The four indicators of affine slices l=a,m=b belong to the kept code, since their quadratic parts agree and every affine function is kept. Each slice must carry at least one quarter of total squared amplitude for the maximum sign inner product to be at most one half of squared norm. The four slices partition the full set of 64 coordinates; each therefore carries exactly one quarter. This makes the amplitude-squared distribution balanced on each nonzero l and hence uniform by Fourier inversion. It cannot be supported on just 40 coordinates. The argument allows every support, not just a uniform-amplitude puncture.

2. **Two coordinate shortenings followed by any uniform-amplitude 40-coordinate puncture.** Impose f(0)=f(e)=0 for a nonzero e; all two-coordinate choices are affine-equivalent. A 4-flat in F_2^6 that avoids both 0 and e is the support of a weight-16 quadratic word in this shortened code. There are 1,457 such flats. Each point other than 0,e is in 376 of them; each pair of other points is in 120 if their difference is e and 92 otherwise. For replay: the number of four-dimensional affine flats through any fixed affine span of dimensions 0,1,2,3 is 651,155,35,7, respectively, from the Gaussian binomial coefficient. Applying inclusion–exclusion to the two excluded points gives 4*651-2*651+155=1457 flats, 651-2*155+35=376 at one point, and 155-2*35+(35 or 7)=120 or 92 at two points. An arbitrary 40-coordinate choice omits a set of at least 22 of the other points. Fix 22 of them, and let X(F) be the number of those omitted points in a flat. Then sum X = 22*376=8272 and sum X^2 >= 8272+2*binom(22,2)*92=50776 > 6*8272. Thus some flat contains at least seven omissions, leaving a codeword of punctured weight at most nine. It is not the zero word unless the puncture map has a kernel, in which case the projected layer already loses at least a factor two in size. The flat counts were also independently replayed by enumerating the four fibers of every pair of independent binary functionals.

### 19D: arbitrary tails cannot rescue the 256 omitted uniform heads on Kevin Li's body

Scope: retain the 10,668 body points of [Kevin Li, Improved Kissing Numbers in Nineteen and Twenty-One Dimensions, §4 and Table 3](https://hexagonmath.org/pdf/2610.00248v1). Keep the 16 head entries equal in magnitude with a sign pattern from any of the omitted 256 distinct heads (the codeword is constant on the tetrad T, so its original projected tail is zero). Allow any real tail whatsoever, independently per head. The argument below rules out even a single such ray, before any compatibility with added points. It does not cover nonuniform head amplitudes or changes of the body.

Work in the orthogonal-sum chart with four T coordinates of sum zero, and rescale each proposed ray to head entries ±1. Write r=||t|| and Δ=max(t_i)-min(t_i). As t has four entries of mean zero, r²≤Δ²: the mean square is at most Δ²/4, by averaging (t_i-min(t))(max(t)-t_i)≥0. The body contains every tail root 2(e_i-e_j), hence its maximum dot against the proposed vector is at least 2Δ. Both the roots and the mixed octad vectors below have squared norm 8, so the kissing threshold is sqrt(32+2r²). Already the roots imply r≤4.

For each pair i,j of T there is an octad with intersection exactly that pair (there are 16, by Lemma 4.1). On its six head coordinates, the omitted sign word has even parity, since it is in E, the octad is in the dual, and the sign on T is constant. Thus an odd-sign body vector can match all six head signs and assign tail signs +1,-1 in either order; both orders have the required one minus sign on the pair. Taking the maximum-range pair yields a body dot at least 6+Δ≥6+r. But (6+r)²-(32+2r²)=4+12r-r²>0 for 0≤r≤4. Therefore no real tail extends any of these flat heads without changing the body. The next viable change must affect the head amplitudes/support or actual middle layer, not just tail orientations.


### 27D: the entire flat-sign carrier with variable amplitudes and arbitrary real tails is insufficient

Keep all 196,560 Leech roots in the 24-dimensional equator, in squared norm 32. Each added row may have its own body $as$, where $a\geq0$ is real and $s\in\{\pm1\}^{24}$ is unrestricted, and its own real tail of squared norm $32-24a^2$ in the other three coordinates. No tail poles are required, no common amplitude or sign coset is assumed, and the zero body is allowed. All existing and new pure poles are already in this class. For this class alone there are at most **10,368 additions**, hence at most **206,928** total, below [Takhanov's 210,108](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1).

The extended Golay covering radius is at most four, by the perfect length-23 puncture argument in the pole/sign-bank entry above. Use a nearest extended Golay sign word and put the exceptional coordinate of its long Leech root at a disagreement, or anywhere if there is none. Its dot with $s$ is at least 20. Equatorial compatibility therefore requires $a\leq4/5$. Upon normalizing total norm to one, write body length $x=a\sqrt{24/32}\in[0,\sqrt{12/25}]$; every tail is nonzero.

Partition the unit tail sphere by the six dominant-coordinate faces of the cube. Subdivide each $[-1,1]^2$ face into a $6\times6$ grid, assigning ties to one cell. Radial normalization of a face is 1-Lipschitz in intrinsic path length since the face stays at norm at least one. Two directions in one cell thus subtend angle at most $\sqrt2/3$, and their cosine $c$ is at least $1-(\sqrt2/3)^2/2=8/9$. There are 216 cells.

For two rows with sign distance $d\leq11$, the total dot is
$$
(1-d/12)xy+c\sqrt{1-x^2}\sqrt{1-y^2}.
$$
It is separately concave in $x,y$, so its minimum over the rectangle of allowed lengths is at one of four corners. At the both-positive maximum-length corner it is at least $1/25+(13/25)(8/9)=113/225>1/2$; the other corners are at least $8/9$ or $(8/9)\sqrt{13/25}>1/2$. Thus each cell contains distinct sign words at Hamming distance at least 12, even when individual amplitudes and directions differ. Their normalized sign Gram matrix in dimension 24 has off-diagonal entries in $[-1,0]$, hence $\sum G_{ij}^2\leq2m$ (use $t^2\leq-t$ and $\sum G_{ij}\geq0$). The rank inequality gives $m^2/24\leq2m$, i.e. at most 48 rows per cell. Multiplying gives $216\cdot48=10,368$.

This rules out a stand-alone whole flat-sign extension even without the old poles. It does not bound a mixture with nonflat midpoint or off-ray additions, or an extension that removes Leech roots.


### 33D: equal-radius pentagonal phases cannot replace the dense layer by a full affine bank

Take 16 mutually orthogonal real 2-planes, with one regular pentagon of a common circumradius in each plane. A row is the direct sum of one vertex per pentagon, zero in the remaining real dimension. Allow an arbitrary rotation of each entire plane, and arbitrary selection of the words. On normalizing the rows, if a difference word in \(\mathbb Z_5^{16}\) has \(i\) coordinates of type \(\pm1\) and \(j\) of type \(\pm2\), the spherical threshold \(1/2\) is exactly \(32-5(i+j)+(i-j)\sqrt5\le0\).

For the 153 character types \((a,b)\), let \(K_{a,b}\) be the average of all characters with \(a\) coordinates of frequency \(\pm1\) and \(b\) of frequency \(\pm2\). These functions are real and positive definite, normalized to one at zero. The following exact certificate constructs \(F=c_0+\sum c_{a,b}K_{a,b}\) with \(c_0>0\), \(c_{a,b}\ge0\), and \(F\le0\) on all 119 legal nonzero types. Summing \(F\) over all ordered differences of a code of size \(M\) gives \(c_0M^2\le MF(0)\), and \(F(0)/c_0=12302688705436/33333333\) lies strictly between 369,080 and 369,081. The replay counts characters by their five possible residues, and checks signs in \(\mathbb Q(\sqrt5)\) with exact rational arithmetic; the floating-point linear program used to locate the coefficients is not needed to verify them.

Consequently any **single affine \(\mathbb F_5\)-linear bank** has at most \(5^7=78,125\) rows: the first larger possibility \(5^8=390,625\) is excluded even before sparse compatibility. Under the pinned 370,556 witness's nondense layers this gives at most 317,609, not competitive with Carder. The exact 369,080 cap applies even to nonlinear selections in this single untagged equal-radius phase product, but does not individually rule out a nonlinear replacement combined with sparse layers. Variable plane radii, different polygon alphabets, or coupling distinct tags in the extra coordinate are not covered.

Exact standalone replay:

```python
from collections import defaultdict
from fractions import Fraction as Q
from math import comb
weights={(a,b):Q(v) for a,b,v in [
    (0,1,'1389983757/100000000'), (0,2,'844272609/50000000'), (0,4,'297024641/25000000'), (0,5,'193939293/10000000'), (0,7,'4279095927/50000000'), (0,11,'81736741011/100000000'),
    (0,16,'270652250181/100000000'), (1,0,'1239957571/50000000'), (1,1,'4505725787/20000000'), (1,2,'5977947113/25000000'), (1,3,'251815439/100000000'), (1,4,'23976260143/100000000'),
    (1,5,'32421201603/100000000'), (1,6,'14136035137/100000000'), (1,8,'3579540377/50000000'), (1,11,'600426886/390625'), (1,15,'781357611757/100000000'), (2,0,'6011645019/25000000'),
    (2,1,'158918286577/100000000'), (2,2,'64317289947/50000000'), (2,4,'139380800719/100000000'), (2,5,'130724017877/100000000'), (2,9,'3923013947/20000000'), (2,12,'30968758723/25000000'),
    (2,13,'41077060081/100000000'), (2,14,'155112892579/20000000'), (3,0,'142035881949/100000000'), (3,1,'172312629359/25000000'), (3,2,'428123218411/100000000'), (3,3,'20492598089/100000000'),
    (3,4,'7224409353/2000000'), (3,5,'95022319567/100000000'), (3,7,'4296262613/50000000'), (3,12,'133524268193/100000000'), (3,13,'4287387103/1562500'), (4,0,'102623209831/20000000'),
    (4,1,'1826923854943/100000000'), (4,2,'87527673459/12500000'), (4,4,'397747641623/100000000'), (4,9,'65831061927/100000000'), (5,0,'683773537967/50000000'), (5,1,'874941538727/25000000'),
    (5,2,'843816857213/100000000'), (6,0,'588993440281/25000000'), (6,1,'3869241932529/100000000'), (6,10,'47928633437/100000000'), (7,0,'3190695142353/100000000'), (7,1,'798491210971/25000000'),
    (7,3,'66624884929/50000000'), (8,0,'484460351667/20000000'), (8,1,'88393926569/25000000'), (8,3,'438391684773/100000000'), (8,4,'132266296909/50000000'), (9,0,'744758117359/50000000'),
    (9,2,'848256976871/100000000'), (9,4,'133736117/312500'), (10,2,'6205928777/800000'), (10,4,'13119796433/12500000'), (11,1,'245255217031/25000000'), (11,2,'68067997811/25000000'),
    (11,4,'8477046627/12500000'), (12,0,'8692044357/50000000'), (12,1,'407514967381/50000000'), (12,2,'520339161/25000000'), (13,0,'201534783631/100000000'), (13,1,'397448177333/100000000'),
    (13,3,'11923689573/50000000'), (14,0,'113156617377/100000000'), (14,1,'18910620873/20000000'), (15,0,'35971330223/100000000'), (15,1,'11881825203/100000000'), (16,0,'859770319/20000000'),
]}
n=16
c0=Q(99999999,10**8)
def le(a,b): # a+b sqrt(5) <= 0
    if b>=0:return a<=0 and a*a>=5*b*b
    return a<=0 or a*a<=5*b*b
assert c0>0 and all(0<a+b<=16 and w>0 for (a,b),w in weights.items())
modes={k:comb(n,k[0])*comb(n-k[0],k[1])*2**sum(k) for k in weights}
num=0
for i in range(17):
    for j in range(17-i):
        if not le(32-5*(i+j),i-j): continue
        num+=1
        D={(0,0,0):1}
        for z in [0]*(n-i-j)+[1]*i+[2]*j:
            C=defaultdict(int)
            for (a,b,k),v in D.items():
                C[a,b,k]+=v
                for d in (-1,1):
                    C[a+1,b,(k+d*z)%5]+=v
                    C[a,b+1,(k+2*d*z)%5]+=v
            D=C
        A,B=c0,Q(0)
        for (a,b),w in weights.items():
            vals=[D.get((a,b,k),0) for k in range(5)]
            assert vals[1]==vals[4] and vals[2]==vals[3] and sum(vals)==modes[a,b]
            A+=w*Q(2*vals[0]-vals[1]-vals[2],2*modes[a,b])
            B+=w*Q(vals[1]-vals[2],2*modes[a,b])
        assert le(A,B),(i,j,A,B)
upper=(c0+sum(weights.values()))/c0
assert num==119 and 369080 < upper < 369081
assert 5**7 + (370556-2**17)==317609<370577
print('Verified',num,'allowed types and exact upper',upper)
```


### 26D: all real tail-projection directions of the pinned 27D midpoint layer miss the record

Use Takhanov's pinned [210,108-point 27D certificate](https://github.com/k-nic/KissingNumbers/blob/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1/certificates/data/d27_certificate.npz), input SHA-256 8b704bb49503e3a4f6ad6b567690a7a2a9abfb30600f453313eb0510e6d29a94. There are 26,496 midpoint rows and 300 auxiliary rows. Keep any subset of the intact 196,560-point Leech equator, and project any subset of these additions orthogonally off an arbitrary nonzero real normal \(u\) in the three-dimensional tail, renormalizing valid images. All input rows have raw squared norm 128. It is enough to price incompatible projected rows against distinct Leech roots, without imposing any mutual conflicts among the additions. The resulting uniform ceiling is **201,180**, below Takhanov's 201,212 in 26D; in fact it is 196,860 off the three coordinate-axis normals.

A raw equator dot \(s>64\) blocks the projected row for every normal. A raw dot \(s=64\) blocks it whenever the projection strictly reduces its norm, i.e. its tail is not orthogonal to \(u\). Midpoint tails are exactly the twelve \(4(\pm e_i\pm e_j)\). Off coordinate-axis normals no two coordinates of \(u\) vanish. Thus every zero of \(u_i\pm u_j\) comes from two equal nonzero magnitudes, and all zero-tail directions are contained in those for one of the four body-diagonal normals \((1,\pm1,\pm1)\) (choose its signs from those of \(u\), up to simultaneous reversal). For each of these four worst-case zero patterns, match all 26,496 midpoint rows to distinct Leech blockers, using only the two known owner endpoints (\(s>64\)) and \(s\ge64\) when the tail is not orthogonal to the chosen diagonal. This gives at most \(196560+300=196860\). For the three coordinate axes use the same midpoint rule plus the exact auxiliary-row incompatibility \(s>0,\ s^2>32(128-h^2)\), where \(h\) is the dropped integer tail coordinate. Each of the three replays matches 22,176 rows, giving \(196560+26796-22176=201180\). Both signs of every nonzero tail height are included here, unlike the earlier one-sided bound. Arbitrary different carriers, simultaneous independent projections or later modifications of vectors are not covered.

Replay (the two downloaded source arrays are in the integer normalization of the earlier one-sided entry). \(L\) is the full normalized-integer Leech array sorted lexicographically (local `L.npy` SHA-256 68b3f12fa1d7024c6e3fafd91b3ea616526ccb1299b76c3b6e6e7d53d89ff302). Form \(A\) as the original `added_integer` rows at `midpoint_rows` in stored order, \(E\) as the corresponding `midpoint_endpoints`, and \(B\) as the 300 remaining rows in ascending original index order. Use `np.random.default_rng(20261201)`: take the first 32,768 indices of a permutation of the full root array, and in each successive midpoint row use `rng.choice` without replacement to select 24 indices among its sampled \(s\ge64\) blockers. Start each bipartite graph with the two endpoints per midpoint; add these sampled edges for nonzero projected heights only. Diagonal graphs then have one matching covering every midpoint. For the axis graphs additionally scan all roots for each of the 300 auxiliary rows, greedily retaining a random sample of at most 60 of the strict blockers by the same RNG; skip zero vectors. Use maximum bipartite matching on the resulting sparse graph. The four counts are all 26,496, and the three axis counts all 22,176. Independently replay each matching with exact integer dot products, checking both every inequality above and pairwise distinctness of all matched root indices. Floating matrix multiplications used in candidate discovery operate on exact integer data within the exact binary32 range; only the returned matching is used for certification. The four-diagonal witness hash for concatenated little-endian int32 indices in order \((1,-1,-1),(1,-1,1),(1,1,-1),(1,1,1)\) is b8f3ac4fa48c7d6322e11b4e2ab81de2762317582978682d56d921a43398251a in one replay.


### 33D: whole tagged quinary cyclic banks on 13 common pentagons are too small

Replace the 131,072 binary dense vectors by full affine banks of an \([13,5]\) cyclic code over \(\mathbb F_5\), allowing independent nonzero coordinate multipliers and affine shifts **in every bank**. Use the same 13 perpendicular planes and the same regular pentagon in each plane for all banks, equally scaled inside each word; add one arbitrary constant real 7-dimensional tag per bank. Tag lengths may vary. This class has at most **118,750** rows, not enough to improve the dense layer while keeping the incumbent nondense count.

Write \(a,b\) for the numbers of \(\pm1,\pm2\) coordinates of a phase difference. Its scalar-product deficit from 1 in the unit body is \([5(a+b)+(b-a)\sqrt5]/52\). The three degree-4 factors of \(x^{13}-1\) over \(\mathbb F_5\) are \((1,1,4,1,1),(1,2,1,2,1),(1,3,0,3,1)\) in ascending coefficient order, plus \(x-1\). All nontrivial irreducibles have degree 4 since \(5\) has order 4 mod 13. Their pair products are all the dimension-5 cyclic generators. Multiplying coordinate indices by 2 and 4 sends the first pair product \(g=(1,3,2,2,0,2,2,3,1)\) to the two other cyclic subspaces. This can be checked on the five shifts \(x^j g\) by polynomial remainder. Coordinate sign changes are isometries, so only multiplication-by-2 masks need be considered. Closure under doubling of every linear bank means both deficit signs must meet the threshold \(26\) in the numerator. The following exact scan leaves 156 viable masks; they are three orbits of 52 under cyclic rotation, multiplication of indices by 5, and complement, with reps 17,21,85. For each rep the minimum nonzero numerator is \(40-6\sqrt5\). In the fixed context of this scan adding any tail could only tighten the within-bank constraint, so there are no additional viable masks with nonzero tags.

```python
from itertools import product
g=(1,3,2,2,0,2,2,3,1)
n=13
def sign(a,b):
    if not b:return (a>0)-(a<0)
    if a>=0 and b>0:return 1
    if a<=0 and b<0:return -1
    return ((a*a>5*b*b)-(a*a<5*b*b))*(1 if a>0 else -1)
bits=(1<<n)-1
pairs=[]
for message in product(range(5),repeat=5):
    if next((a for a in message if a),None)!=1:continue # scalar orbit
    v=[0]*n
    for i,a in enumerate(message):
        for j,b in enumerate(g):v[i+j]=(v[i+j]+a*b)%5
    u=sum((x!=0)<<i for i,x in enumerate(v))
    w=sum((x in (2,3))<<i for i,x in enumerate(v))
    pairs.append((u,w))
assert len(pairs)==781
def type_pair(u,w,mask):
    d=u.bit_count()
    return d, abs(d-2*(w^(u&mask)).bit_count())
ok={m for m in range(bits+1) if all(sign(5*d-26,-b)>=0 for d,b in
     (type_pair(u,w,m) for u,w in pairs))}
assert len(ok)==156
def rewrite(m,fn):
    return sum(1<<fn(i) for i in range(n) if m>>i&1)
for start in (17,21,85):
    orbit={rewrite(start,lambda i:(u*i+v)%n)^j
           for u in (1,5,8,12) for v in range(n) for j in (0,bits)}
    assert len(orbit)==52 and orbit<=ok
    ok-=orbit
    items={type_pair(u,w,start) for u,w in pairs}
    assert (8,6) in items and all(sign(5*d-40,6-b)>=0 for d,b in items)
assert not ok
```

For each of the three representatives, all \(5^8\) affine syndromes have a word of deficit numerator at most \(30-2\sqrt5\); the replay below checks this directly by enumerating the \(5,719,013\) in-ball words including zero and marking their exact modular remainders. If two banks have different linear parts, their difference still contains a coset of either one, so their maximum raw body dot is at least \(q=(22+2\sqrt5)/52\) without any common-code hypothesis.

Within each bank the normalized squared tag length is capped by \(\lambda=(14-6\sqrt5)/(40-6\sqrt5)\), because its body has maximum dot \(c=(12+6\sqrt5)/52\). For two banks of normalized length parameters \(r_1,r_2\in[0,\sqrt\lambda]\) and unit tag dot \(t\), one cross pair has full dot at least \(q\sqrt{1-r_1^2}\sqrt{1-r_2^2}+t r_1r_2\). This expression is separately concave in the lengths. Its three corners with a zero length exceed \(1/2\) already: \(q\sqrt{1-\lambda}>1/2\) is equivalent to \(\sqrt5>134/61\). Its fourth corner exceeds \(1/2\) whenever \(t>(3-\sqrt5)/8<12/125\). A zero tag therefore cannot coexist with any other bank; otherwise the tag directions have maximum dot at most \(s=12/125\). The positive-definite zonal polynomial \((t+1)(t-s)\) in dimension 7 gives \(|T|\le 2(1-s)/(1/7-s)=1582/41<39\), by nonpositive off-diagonal values, positive centered quadratic and linear terms, and constant term \(1/7-s\). Thus \(38\cdot3125=118750\) is the ceiling. The result does not apply to continuously rotated pentagons between banks, noncyclic bodies, other dimensions, or a concurrent upgrade of the sparse layer.

Independent exact syndrome replay (C++17):

```cpp
#include <array>
#include <vector>
#include <iostream>
#include <cassert>
#include <algorithm>
using namespace std;
constexpr int dims=13, syn=8, num=390625;
int w[9]={1,3,2,2,0,2,2,3,1};
int base[dims][syn]={},pow5[syn]={};
vector<unsigned char> seen;
int mask=0;unsigned long long leaf=0;
bool nonpositive(int A,int B){
  if(B>=0) return A<=0 && A*A >= 5*B*B;
  return A<=0 || A*A <= 5*B*B;
}
void visit(int j,int a,int b, std::array<unsigned char,syn> s){
  if(!nonpositive(5*(a+b)-30,b-a+2))return;
  if(j==dims){
    int h=0;for(int k=0;k<syn;k++)h+=s[k]*pow5[k];
    seen[h]=1;++leaf;return;
  }
  visit(j+1,a,b,s);
  const int m=(mask>>j&1)?3:1;
  for(int x=1;x<=4;x++){
    auto t=s;
    for(int k=0;k<syn;k++)t[k]=(s[k]+m*x*base[j][k])%5;
    bool c=x==1||x==4;
    visit(j+1,a+c,b+!c,t);
  }
}
int main(){
  pow5[0]=1;for(int k=1;k<syn;k++)pow5[k]=pow5[k-1]*5;
  for(int j=0;j<dims;j++){
    auto a=vector<int>(dims,0);a[j]=1;
    for(int t=dims-1;t>=syn;t--){
      int c=a[t];
      for(int v=0;v<=syn;v++)a[t-syn+v]=(a[t-syn+v]+25-c*w[v])%5;
    }
    copy(a.begin(),a.begin()+syn,base[j]);
  }
  for(int m:{17,21,85}){
    mask=m;leaf=0;seen.assign(num,0);visit(0,0,0,{});
    int covered=count(seen.begin(),seen.end(),1);
    cout<<m<<" covered "<<covered<<"; enumerated "<<leaf<<endl;
    assert(covered==num);
  }
}
```


### 33D: all mixtures of two global pentagon phases in the same cyclic-bank family

Use the preceding [13,5] cyclic bank family, same common 13 planes, arbitrary 7D tag lengths/orientations and arbitrary affine shifts and coordinate multipliers per bank. More sharply, **each common-pentagon phase can carry at most two entire banks** even if their linear parts are chosen independently. This also handles two phases obtained by a simultaneous half-step in all planes: their two subcollections each obey the bounds independently, for a total of at most 12,500 rows. No constraints between the two phase subcollections are used.

Let \(s=\sqrt5\), and \(\lambda=(14-6s)/(40-6s)\) the upper bound on squared normalized tag length. For any positive cross-body dot \(q\), the cross dot cannot be less than the minimum of \(q\sqrt{1-r^2}\sqrt{1-u^2}-ru\) over \(0\le r,u\le\sqrt\lambda\), since unit tag dot is at least \(-1\). This function is concave in each argument, and its least corner is \(q(1-\lambda)-\lambda\). Thus the maximum cross-body dot must be at most \(q_*=(34-9s)/26\). For any reference bank with linear part \(C\), every affine \(C\)-coset in the cross differences must have minimum deficit numerator at least \(52(1-q_*)=18s-16\).

Repeat the preceding standalone syndrome enumerator with cutoff \(\operatorname{nonpositive}(5(a+b)+16,b-a-18)\) in place of its original cutoff, and list the unmarked syndromes (this cut never equals the irrational threshold). In all three repetitions the exact count enumerated including zero is 3,659,813. No syndromes survive for masks 17 and 85. For mask 21 exactly these survive in base-five index encoding:
\[
37015,\quad 60510,\quad 113695,\quad 162740,\quad 167995,\quad 242155,\quad 244285,\quad 374580.
\]
Use addition and subtraction digitwise mod 5. The set contains no five-point affine line: for each distinct \(a,b\) in the list, test \(a+t(b-a)\) for \(t=0,\ldots,4\). It also contains no difference \(a-b\) of distinct entries \(a,b\) from itself, checked by the same 56 ordered pairs. Therefore any second bank with a different linear part is impossible: in the reference quotient its affine image would contain a full line. A second possible bank with the identical linear part must use one listed difference syndrome. A third would need two such syndromes whose difference is also listed, impossible. Common-phase two is an upper bound only; this argument need not show it is attained with tags.

A small exact positive check shows why different phases were not dismissed from the other calculation: for mask 21 use shift 0 in the first bank and the global negation of the bank shifted by syndrome 27898 in the second. Its offset before multiplying coordinates 0,2,4 by 2 is \((3,4,0,3,4,3,1,0,0,0,0,0,0)\). Enumerating the 3,125 ordinary words in this translate gives largest deficit numerator \(60+8\sqrt5\), giving negated cross dot \((8+8\sqrt5)/52<1/2\). This shows that distinct phases can bypass the older pair threshold for one pair; it does not produce a competitive layer. More independent phases (or a new body code) would be necessary to scale this interface. Nothing here rules out continuously changing or differing per-plane phases between many banks.


### 34D: orientation-independent bound on two complete affine ternary triangle banks

Use 17 mutually orthogonal Euclidean planes, a unit equilateral 3-symbol palette in each (arbitrary angular phase/orthogonal frame), and equal radial weight across planes. One bank is a full affine ternary code. The squared norm is 17 and body inner product is \(17-3d/2\), where \(d\) is the Hamming distance, so \(d\ge6\). This gate uses **no** octad or star conflicts and is distinct from the earlier test of two coordinate pairings.

An exact Krawtchouk LP bounds even a nonlinear single bank by \(1{,}003{,}833/13\approx77{,}217.923\). For \(q=3,n=17\), take
\[
F(i)=15912+\sum_k c_k K_k(i),\quad K_k(i)=\sum_{j=0}^k(-1)^j2^{k-j}\binom{i}{j}\binom{17-i}{k-j},
\]
with degrees \((1,2,3,4,5,6,7,10,11,14,15,16)\) and coefficients \((9856,5775,3150,1560,672,231,50,7,6,15,42,56)\). All nonconstant coefficients are positive; integer substitution gives \(F(i)=0\) for \(i=6,\ldots,17\) and \(F(0)/15912=1{,}003{,}833/13\). The standard positive Fourier/Krawtchouk sum over code pairs therefore proves the bound. A full affine bank must have size a power of 3, hence at most \(3^{10}=59{,}049\). Any two such banks, even using unrelated frames and ignoring all cross conflicts, together have at most 118,098 rows; the pinned sparse stock of 259,932 points thus cannot reach the necessary 391,009. This is independent of every pairing inspected earlier.

For banks on the same 17 planes, an even wider framework sometimes demands that the cross-compatibility be automatic for every word of two ambient product palettes, before any code is chosen. In each plane the largest cross dot of two full unit equilateral palettes is at least \(1/2\), with equality only at the antipodal palette. The largest total cross dot is the sum of those maxima, so the \(17/2\) budget requires antipodality in *every* plane. Thus there are never three distinct pairwise automatically compatible palettes. This does not exclude arbitrary nonlinear two-bank codes (the twice-LP bound is still larger than 131,077), unequal radial weights, or three or more truly coupled code subsets with cross restrictions.


### 26D/27D: stacks of entire parallel Leech layers cannot compete, even without periodicity

Consider a packing of minimum center distance \(2\) in \(\mathbb R^{24+k}=E\oplus E^\perp\), \(k=2,3\), built from entire Leech-lattice translates in parallel \(E\)-fibres. Each layer may have its own shift and orientation within \(E\); the heights may be nonperiodic, with no additive closure assumptions. Use the normalization in which \(\Lambda_{24}\) has minimum squared norm 4 and covering radius \(\sqrt2\) ([Borcherds](https://math.berkeley.edu/~reb/papers/leech/leech.pdf), introduction). For any point of one layer, the horizontal body is within \(\sqrt2\) of some point of the other layer's full horizontal lattice. Packing therefore forces every pair of distinct layer heights to have distance at least \(\sqrt2\); a second different layer in the same fibre is impossible.

Take an arbitrary center as origin. Its home layer supplies 196,560 contacts. A nonzero height \(h\) can supply only if \(\sqrt2\le\|h\|\le2\). At each such height all contact bodies have norm \(\sqrt{4-\|h\|^2}\le\sqrt2\); any two differ in length at least 2, so their mutual body dot is nonpositive. There are at most 48 such bodies: if nonzero normalize to unit norm and use the Gram-rank bound for an obtuse code in dimension 24, and if all are zero there is at most one. Two different contacting heights, of lengths \(a,b\in[\sqrt2,2]\), project onto the unit tail sphere with dot at most \((a^2+b^2-2)/(2ab)\le3/4\). For each variable the expression is convex with the other fixed, so the maximum occurs at one of the four corners, giving the last inequality. Thus if \(k=2\) there are at most 8 contacting heights (\(2\pi/9<0.7\) and \(\cos(0.7)\ge 1-0.7^2/2>3/4\)). If \(k=3\) the disjoint half-angle cap area bound is \(M\le2/(1-\sqrt{7/8})<31\), since \(7\cdot31^2<8\cdot29^2\). It follows that the local kissing numbers of these full-layer packings are at most **196,944 in 26D** and **198,000 in 27D**.

For a lattice gluing with full Leech sublattice there is an even easier sharper gate. Its projected height group is a rank \(k\) lattice \(H\), since \(E\) is spanned by the 24 independent Leech lattice vectors. No proper extension in the zero-height fibre is possible by the covering radius. There are \(2^k-1\) nonzero classes modulo \(2H\); the zero class cannot have a contacting height. If two heights \(h_1,h_2\) in one class are not antipodes and are distinct, then \((h_1\pm h_2)/2\) are nonzero elements of \(H\). Their squared norms sum to \((\|h_1\|^2+\|h_2\|^2)/2\le4\), and each is at least 2. Equality forces both original heights of length 2 and orthogonal, each with a single contact body. So each class carries either at most two short heights (48 contacts each), or at most \(2k\) length-2 heights. This gives bounds **196,848** and **197,232** for 26D and 27D lattice gluings. Both versions are far below [Takhanov 201,212 and 210,108](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). This does not rule out sublattice/intermittent fibres, packs retaining only the equatorial minimal shell rather than entire parallel layers, or a wholly different lattice carrier.


### Leech sublattice-fibre pivot: a proper horizontal sublattice loses at least 70,980 old contacts

The 26D/27D full-fibre obstruction motivates using thinner horizontal lattice fibres to get room for closer transverse layers. There is a large exact initial price, for **every** proper subgroup of the Leech lattice \(\Lambda\) as a horizontal lattice, not just some fixed index-two family: it retains at most **125,580** of the 196,560 equatorial minimal vectors. This is a home-layer price only, not a bound for the resulting full packing or for arbitrary subsets.

Let \(S\) be the minimal shell (squared norm 4) and \(B=S\setminus H\) for a proper additive subgroup \(H\subsetneq\Lambda\); \(B\ne\emptyset\) since the shell contains a lattice basis, and \(B\) is antipodal. For each \(b\in B\), its 4,600 shell neighbors with \(b\cdot u=2\) pair under the fixed-point-free involution \(u\mapsto b-u\); the latter is again a norm-4 vector of dot 2. At least one of each pair is outside \(H\), since their sum is \(b\). Thus in the graph on \(S\) with edges of dot \(+2\) **or** \(-2\), the induced subgraph on \(B\) has minimum degree at least 4,600. The shell size, neighbor counts, basis, and spherical 11-design facts follow from [Cohn–Kumar and its references](https://annals.math.princeton.edu/wp-content/uploads/annals-v170-n3-p01-p.pdf).

For exact spectral replay let \(t=(u\cdot v)/4\). The contact indicator on shell dot values is \(f(t)=-256t^2(t^2-1/16)(t^2-1)/9\); the antipodal identity indicator is \(h(t)=64t^2(t^2-1/16)(t^2-1/4)/45\). Hence on the even subspace the adjacency equals the kernel of \(f+20h=(64/3)(t^4-t^2/16)\) minus \(40I\). On constants its eigenvalue is 9,200. Use the spherical 11-design to orthogonalize the degrees 0, 2, 4 and multiply each normalized Gegenbauer coefficient by \(196560\) divided by its harmonic dimension. The two nonconstant coefficients are \((64/3)(17/112)(23/24)\) and \((64/3)(575/728)\); dimensions are 299 and 17,250. After subtracting 40 the eigenvalues are 2,000 and 152; every remaining even eigenvalue is \(-40\). The even indicator of \(B\) therefore obeys
\[
 4600\le \frac{\mathbf 1_B^T A\mathbf 1_B}{|B|}
 \le 9200\,\frac{|B|}{196560}+2000\left(1-\frac{|B|}{196560}\right).
\]
Thus \(|B|\ge196560\cdot13/36=70,980\). Attaining the 26D or 27D total record by this formalism would require very substantial off-fibre layers to pay for the penalty. This deduction does not apply to a finite home shell subset that does not come from membership in an additive subgroup, or to a different home lattice.


### 40D: a whole regular-hexagon carrier from shortened ternary QR admits exactly two phase banks

Use 20 equal-radius orthogonal planes. Within each plane a unit symbol is \((-1)^b\exp(2\pi i a/3)\) with \(a\in\mathbb F_3\) and \(b\in\mathbb F_2\). Use one pinned [Grassl construction of a ternary \([20,10,7]\) QR-derived code](https://www.codetables.de/BKLC/BKLC.php?q=3&n=20&k=10) \(C\) for the ternary words, repeating precisely that whole \(C\) (or one common affine translate) for every selected global binary phase mask. This is a new nonbinary carrier; no overlaps with the existing sparse stock are needed to bound it.

For two phases differing on binary mask \(z\), and a pair of rows with ternary difference of support mask \(m\), total squared distance before normalization is
\[
|z|+3\,d_H(z,m).
\]
Indeed the binary/ternary coordinate changes \((0,0),(1,0),(0,1),(1,1)\) have squared costs \(0,4,3,1\) respectively. The required distance squared is at least 20. Let \(D(z)\) be the Hamming distance to the set of ALL support masks of \(C\), including zero. Thus a nonzero phase difference is admissible exactly when \(|z|+3D(z)\ge20\).

Exact replay: take \(g=(2,2,2,1,1,0,2,0,2,0,0,1)\) in increasing powers, one of the degree-11 factors of \(x^{23}-1\) over \(\mathbb F_3\). Take its first 12 cyclic-code shift rows; truncate them to coordinates 0–21 (this punctures coordinate 22 and the separate extension coordinate). Shorten at positions 20,21 by performing elimination mod 3 on these columns, then discard the two pivot rows and columns. Enumerating all \(3^{10}=59,049\) distinct resulting words gives min weight 7 and 27,469 distinct support masks. Initialize \(D(m)=0\) on the support set and 21 elsewhere. For each of 20 axes update each neighboring hypercube pair simultaneously by \((a,b)\leftarrow(\min(a,b+1),\min(b,a+1))\). This exact min-plus transform computes every shortest Hamming distance. The admissible nonzero weight histogram is \(\{11:4,14:2192,17:219,18:84,20:1\}\) (independent JS and NumPy replays).

No three phases coexist. If they did, the three pairwise differences XOR to zero and their weights sum to an even value at most 40. The histogram forces exactly two differences of weight 11 (all even weights are at least 14; pairing 11 with 17 and a third of at least 14 is already too much). The four weight-11 masks are \(408889,636026,832110,1001011\). Their six pairwise XOR weights are \(10,12,10,6,10,12\); none is admissible. Two phases do coexist, taking 0 and the all-one mask. Hence the exact whole-carrier size is **118,098**, far below the incumbent 589,824-point dense layer even before any cross-shell checks. This rules out repeating this fixed QR-derived ternary code through six-symbol phases, not arbitrary additive codes over the hexagon, different ternary cosets assigned per phase, different shortenings, unequal radii, or coupled nonlinear banks.


### 26D/27D: all variable-radius even-magnitude ten-support bodies inside Golay dodecads

Try a new broad nonflat carrier: keep all 196,560 equatorial Leech roots. Each added unit row has a body with independent magnitude \(a\ge0\), arbitrary signs on any ten coordinates contained in an extended Golay dodecad, and an arbitrary real 2D or 3D tail. The ten-support may differ at every row; no linearity, prescribed angular directions, or common radius required. The maximum additions in this carrier are at most **1,664 in 26D** and **11,776 in 27D**, counting zero-body rows too. Thus totals at most 198,224 and 208,336, short of Takhanov 201,212 and 210,108. This does not cover mixing these rows with other off-equator carriers, or deleting any Leech roots.

**Exact maximal body radius.** Use raw Leech roots of norm \(\sqrt{32}\). A Golay octad meets a dodecad in at most six positions by minimum code distance eight. No nonzero Golay word is supported in the chosen ten-set (any nonzero word would have to be an octad), so self-duality of the Golay code implies its projection on the ten-set is surjective. A long Leech root is a Golay sign pattern \(s\) with one exceptional entry replaced by \(-3s_i\). Put the exceptional entry in the ten-set and use surjectivity to match its ten resulting signs to the added body. Its dot with the unnormalized body is \(12a\), so keeping the normalised root forces \(12a/\sqrt{32}\le1/2\), i.e. \(a\le1/\sqrt{18}\) or body squared norm \(\le5/9\). The raw two-coordinate and octad Leech dots are also bounded by \(8a\) and \(12a\), respectively, hence this radial cap is genuinely accessible. (Standard extended Golay/Leech conventions as in the repository’s exact shell replays.)

**A common angular bin holds at most 128 rows.** Suppose within the tail bin all unit directions have dot \(c>7/8\). Write the underlying normalized sign heads as \(u,u'\), with \(\langle u,u'\rangle\) a multiple of \(1/10\). For lengths \(x,y\in[0,\sqrt{5/9}]\), if the head dot is at least \(1/5\), the total dot is at least
\[
  \tfrac15 xy+c\sqrt{1-x^2}\sqrt{1-y^2}>\tfrac12.
\]
To see this use separate concavity; at all four corners the claim holds, including both nonzero where it is \(1/9+4c/9>1/2\). Thus the bin's head directions form a unit \(24\)-dimensional code of max dot at most \(1/10\). The Delsarte polynomial \((t+1/3)^2(t-1/10)\) has positive Gegenbauer coefficients except for no required terms above degree 3, constant coefficient \(1/80\), value at 1 equal to \(8/5\), and is nonpositive on the entire admissible interval. The ratio gives 128. For a zero body, assign any underlying ten-sign direction: the same corner argument proves it cannot coexist in that bin with another row, so no change in count.

**Bin cover in 2D and 3D.** For the circle, use 13 equal arcs: maximum within-arc separation is \(2\pi/13< 44/91<1/2\) by \(\pi<22/7\), hence dot \(>7/8\). For the sphere use the 92 vertices of the three-frequency subdivided regular icosahedron, normalized after flat subdivision. Adjacent small triangles have underlying integer barycentric weights adding to 3; for each edge within a small triangle, the possible data \( (a\cdot b,\|a\|^2,\|b\|^2)\), up to exchange, are \((6,5,9),(4,5,5),(3,3,5)\). Frame Gram has common off-diagonal \(e=1/\sqrt5\), and raw product is \(a\cdot b+(9-a\cdot b)e\). Comparing normalized products against \(29/32\) by squaring, using \(447/1000<e<448/1000\) in the numerator/denominator respectively, gives integer margins at least 569701440. Thus every pair of unit vertices inside a small triangle has dot \(>29/32\). Any unit direction covered by the radial projection of that triangle is \(z/\|z\|\) for a convex combination \(z=\sum\lambda_i v_i\) of its normalized vertices. Then
\[
 \|z\|^2 > 29/32+(1-29/32)/3 = 15/16
\]
unless the answer is trivially at a vertex. The largest dot of that direction with a vertex is at least \(\|z\|\) by averaging. Assign to a nearest grid vertex. Any two tails assigned the same grid vertex have mutual dot \(>2(15/16)-1=7/8\). This gives \(13\cdot128\) and \(92\cdot128\), respectively, without any floating geometry.


### 34D: coupled additive hexagon phases with an antipodal phase and one extra generator

Use 17 mutually orthogonal Euclidean planes with a regular unit hexagon in each, equal radial weights, arbitrary common orientation of the planes. The additive product carrier is \(T\times B\) with \(T\le\mathbb F_3^{17}\) the ternary symbols and \(B\le\mathbb F_2^{17}\) signs; send \((t,b)\) to the concatenated complex coordinates \((-1)^{b_i}\exp(2\pi\mathrm i t_i/3)\). This tests genuinely varying sign masks, not just independent whole-plane orientations of two affine banks. The claim is that if \(B\) contains the all-one antipodal mask and any other nonzero generator, then **\(\dim T\le9\)**. In particular with exactly two binary generators the entire size is at most **78,732**, below the required 131,077 dense replacements over the pinned 259,932 points, even before comparing any cross-layer pairs. With more generators the size cap \(2^{\dim B}3^9\) may exceed the target and is not an exclusion of those carriers.

For a nonzero binary support \(A\), put \(a=|A|\); for a ternary difference put \(u=|\operatorname{supp}(t)\cap A|\), \(v=|\operatorname{supp}(t)\setminus A|\). Its exact deficit from dot 17 is \(2a+(3/2)(v-u)\), which must reach \(17/2\). Pure differences require binary distance at least five and ternary distance at least six. Take a nonconstant binary mask or its complement to obtain \(5\le a\le8\). For nonzero \(t\), combine \(u+v\ge6\) with \(u-v\le\lfloor(4a-17)/3\rfloor\). Puncturing \(T\) to \(A^c\) is injective, with length/minimum-distance pairs at least \((12,3),(11,2),(10,2),(9,1)\), respectively. The Hamming radius-one bound at length 12 and Singleton at lengths 10 and 9 give dimension at most nine. At \(a=6\) the only additional possibility is a ternary single-parity-check image of dimension ten, with parity coefficients all nonzero. Rescale outside symbols so the check is \(\sum z_i=0\). Its eleven vectors \(0,e_1-e_{11},\ldots,e_{10}-e_{11}\) differ pairwise in exactly two outside coordinates. The corresponding inside-coordinate words must differ in exactly four positions: \(u+2\ge6\) and \(u-2\le2\). This would give eleven ternary length-six words at mutual distance four, but the exact maximum is seven.

Independent enumeration of the last elementary finite fact: translate two fixed words to \(000000\) and \(111100\) using coordinate permutations and nonzero-symbol flips. Enumerate the 240 words of weight four and keep those at distance four from \(111100\); there are 73. Enumerate all subsets at pairwise distance four by taking each possible next word in index order and cutting to its later neighbors. Including the two fixed words, the clique counts for sizes 2 through 8 are \(1,73,828,2736,2820,336,0\). A separate exact greedy-color branch and bound on the unpinned 240-vertex graph also gives maximum six additional words beyond \(000000\). This excludes the four-phase antipodal additive product, not larger binary dimensions, products without the all-one mask, unequal plane radii, nonlinear couples, or a coupled change to the incumbent sparse layers.


### 34D: jointly chosen two-erasure layers on any binary hyperplane split

Use the same explicit Grassl \([34,18,8]\) code as the earlier fixed-erasure section. Choose **any** nonzero binary linear functional on its message space, and an arbitrary possibly different erased pair on each of its two affine fibers. Keep any nonlinear subset of the resulting candidate rows. Even with both erasure pairs and the choice of functional unrestricted, the exact maximum is **131,072** rows. The optimized stock needs 131,077 dense replacements to beat Carder; this whole class cannot do it even ignoring the sparse stock's compatibility.

For an ordinary erased pair \(E\ne\{32,33\}\), the exact prior replay finds weight-eight differences \(u,v,u+v\), all meeting \(E\). Their evaluations under any binary linear functional include a zero. The corresponding nonzero difference partitions each affine fiber with erasure pair \(E\) into forbidden pairs, allowing at most \(65,536\) rows in that fiber. The same conclusion holds for the exceptional erased pair if any of its weight-eight differences meeting the pair is in the kernel. Otherwise all of them are outside the kernel. Independent integer replay strengthens the earlier count: precisely 80 weight-eight differences *meet* \(\{32,33\}\), and all 80 contain both coordinates. Fix one of these differences \(D\). It pairs the exceptional fiber bijectively to the other fiber, and each pair conflicts no matter how the endpoint in the other fiber is erased: at most six disagreements survive on the shared support of size at least 30, giving raw dot at least 18, when the limit is 16. Thus the joint sum is again at most 131,072. The earlier last-two erasure bank attains this ceiling. Replay needs only the earlier 988-word list, all 561 fixed-erasure triangle checks, and equality of the counts 80 meeting and 80 containing the exceptional pair. This rules out every linear one-bit choice of the erasure support, not arbitrary per-row erasures or schemes depending on two or more message bits.


### 27D: every tail-hyperplane projection of the 223,528-point 28D code misses Takhanov

Use the [complete verified 28D witness](../verifications/improved/dim28-takhanov-root-exchange/data/coordinates28_223528.npz), SHA-256 \(\texttt{3556adb1c32b26116bd83df0793e4eca0b007ca1c751da47c50d3e37cb66d5d2}\), integer norm squared 128. Project orthogonally to any hyperplane in the four-dimensional tail, leaving the 24-dimensional body untouched, renormalize every surviving vector, and permit *any* subset. A certificate gives **at most 210,044** in this entire projection class, below Takhanov's 210,108. This is a whole-code continuation from 28D with arbitrary axis, not the earlier 27-to-26 pinned-midpoint projection. It excludes no reassigned tail, independent radial change, oblique projection mixing body and tail, or replacement points.

There are exactly 25,600 disjoint pairs \((b,\pm t)\) of equal body with \(\|t\|^2=32\). The 12 tail lines are \(4(e_i\pm e_j)\). Their pair counts are 2,112 for both lines on supports \(\{0,1\},\{0,3\}\), and 2,144 on the other four supports. If \(t\) has nonzero component of squared size \(s\) along the projection normal, the pair after projection has raw dot \(64+s\) and common squared norm \(128-s\), hence is forbidden. If a direction is not a coordinate line or a line with four equal nonzero absolute coordinates, it is orthogonal to at most three tail lines: with \(k\) zero coordinates and positive absolute-value multiplicity groups \(m_i\), the count is \(2\binom{k}{2}+\sum_i\binom{m_i}{2}\). All nonexceptional directions therefore have bound 204,360 already from disjoint pairs. The 12 exceptional lines preserve six tail lines; the pair-only upper bounds are 210,792 for \(e_0\), 210,664 for \(e_2\), and 210,728 for the other ten.

For each exceptional line, match respectively 748, 620, or 684 of its offending pairs to distinct *equator* rows \((y,0)\), exactly with \(b\cdot y=64\). Such a row conflicts with both projected endpoints because the numerator is unchanged while the projected endpoint's norm shrinks. Each resulting disjoint triangle costs one more row than the already charged pair. All other charged pairs remain disjoint, giving 210,044. These matches need no optimizer. To reproduce them: read the NPZ \(\texttt{points}\); take equator rows in original order and count reflected pairs in a coordinate set, keeping the tail whose first nonzero entry is positive. Sort those representatives lexicographically by all 28 integer entries, apply \(\texttt{np.random.default_rng(20261202).permutation}\), and for each exceptional normal separately retain the first 4,096 representatives with nonzero normal component (or all if fewer). In order, let each representative take the first unused equator row with body dot 64, stopping at the required number above. The generation used blocked binary32 exact integer products (all 24-term absolute sums \(\le24\cdot16^2<2^{24}\)); an independent signed-integer pass checked existence, norms of tails, equal-64 dot and disjointness of every triangle. As a secondary check, literal hyperplane sections without projection have maximum 197,180 over all tail normals, by enumerating the primitive normals defined by independent triples from the 73 distinct tail vectors (120 normals).


### 27D: arbitrary real norm-preserving replacements of complete 28D midpoint palette groups

A different whole-carrier test motivated by preserving exactly the midpoint body lengths lost by projection. From the same [complete 28D witness](../verifications/improved/dim28-takhanov-root-exchange/data/coordinates28_223528.npz), take *all* 51,200 points whose tail has squared norm 32. Group them by exact tail \(4(\pm e_i\pm e_j)\). Select any subset of the 24 groups and replace the old tail shared by each selected group by an arbitrary real three-dimensional vector of norm \(\sqrt{32}\), independently per group; keep all body points of a selected group. Even generously allowing all 172,328 non-midpoint rows for free, there can be **at most 204,488** total points. This is not a bound for per-row or per-fibre replacements, variable body lengths, or non-midpoint redesign.

Partition the old directed palette into three blocks of eight types by matching the four tail coordinates into complementary supports: \(\{01,23\},\{02,13\},\{03,12\}\). For every two distinct groups the largest body dot is 96 for opposite types, 64 for other pairs in the same block, and 48 for cross-block pairs. Thus normalized new tails must have dot at most 0 within a block (indeed exactly \(-1\) for retained original opposites), and at most \(1/2\) across blocks. For \(m\) nonpositively correlated unit vectors in \(\mathbb R^3\), \(\sum_{ij}g_{ij}^2\ge m^2/3\) and \(\sum_{ij}g_{ij}^2\le2m\) by \(t^2\le-t\) for \(t\in[-1,0]\) and \(\sum_{ij}g_{ij}\ge0\). So each block has at most six tails. Equality forces all off-diagonal entries in \(\{-1,0\}\) and zero centroid, giving a complete coordinate octahedron. If any block has six, no unit tail in any other block can have inner product at most \(1/2\) with all three pairs of coordinate opposites: its squared norm would be at most \(3/4\). Otherwise there are at most five groups per block, a total of 15. The largest group size is 2,144, so \(172328+15\cdot2144=204488\).

Exact replay: split the NPZ integer matrix by the 24 distinct tail vectors of norm squared 32; for each of the 276 unordered distinct groups compute the dot matrix of their 24-dimensional body parts (or just find an entry of the required size). There are 12 opposite, 72 other same-block, and 192 cross-block cases. Exact binary32 blocked products are valid by the preceding entry's integer bound, and every maximizing pair was rechecked with a signed-integer dot product. The required proof only uses those attained lower bounds on the body maxima. This gate shows why norm-preserving reassignment by complete palette is not the correct mechanism even before consulting equatorial contacts.

### 40D: the standard binary image of a length-ten Reed–Solomon code has no competitive full affine hyperplane layer

Use the polynomial basis of GF(16) with modulus `x^4+x+1`. Evaluate degree-at-most-five polynomials at the ten elements represented by integers 0–9, without column multipliers, and expand each symbol in four binary bits. A projected flat sign bank on these 40 coordinates needs Hamming distance at least ten. The baseline uses 589,824 dense signs; the external whole 40D comparator is [Carder's 1,139,175](https://doi.org/10.5281/zenodo.24619144).

The weight-5, -6 and -7 nonzero words alone (8, 43 and 260, respectively) meet every GF(16)-linear hyperplane of the six-coefficient message space. To replay: build 24 forty-bit rows by expanding the evaluations of `b*X^j` for `j=0..5` and `b=1,2,4,8`. Gray-enumerate the `2^24-1` nonzero sums and collect the 311 messages of binary image weight at most seven. Enumerate every six-symbol check row `a` whose first nonzero symbol is 1 (1,118,481 checks). For every such `a` find at least one collected message `v` with `sum_i a_i*v_i=0` in GF(16). An independent replay recomputed the low weights by Horner evaluation and marked all checks by solving for the last available nonzero coefficient in the equation, rather than testing the dot product on each normalized check separately. A subset of 171 witnesses already covers all checks.

Every translate of a hyperplane has `16^5=1,048,576` rows, and translation by its nonzero forbidden word partitions those rows into disallowed pairs. Thus even an arbitrary nonlinear subset within one such affine hyperplane has size at most **524,288**, below the incumbent dense layer before shell interactions. This excludes the intended dimension-20 whole GF(16) sublayer in this specific carrier. It does not exclude mixed subsets from different hyperplanes, subspaces that are only GF(2)-linear, modified basis/multipliers, or the whole ambient degree-five carrier. No record table changes.

### 40D: the twice-shortened QR42 layer cannot grow by two arbitrary cosets, or by its farthest three-coset bank

Take the extended binary QR42 construction, shorten at 0 and the infinity coordinate, and drop those coordinates. The resulting [40,19,10] even code C is the weighted-flat dense-bank candidate here, not the different QR48 layer in the incumbent. The 21-bit syndrome coordinate basis can be reproduced by reducing the columns modulo C with highest-bit pivots and packing the 21 free coordinates in increasing order. The resulting forty columns are the 21 unit syndromes followed by:
`1593991,587657,1175314,1805475,1002433,2004866,359811,719622,1439244,1293983,2043833,396789,793578,1587156,539951,1079902,1615419,597745,1195490`.

BFS on the 2^21 syndromes via those forty XOR generators gives coset-leader distances 0 through 9 with counts
`[1,40,780,9880,91390,538226,949816,500428,6589,2]`.
An independent min-plus update over the 40 generator directions obtains the same counts. Thus every pair of distinct cosets has a representative difference of weight <10, whose translation gives a perfect matching of forbidden pairs. Even allowing an arbitrary subset across any two cosets gives at most 524,288, below 589,824 incumbent dense signs. This is not restricted to shifts inside any punctured mother-code image.

The only radius-nine syndromes are 1560189 and 1845571. Each has exactly two radius-at-least-eight neighbors inside the far set, namely the other radius-nine syndrome and their sum 780094. Hence the sole translated triple of cosets with one radius-nine separation and all separations at least eight is the triple with those two nonzero syndromes. Their low differences include hex `1341059` and `58001159` (each weight nine), with XOR `59340100` of weight eight and syndrome 780094. They give a partition into forbidden triangles by translating the triple simultaneously by each member of C. No arbitrary subset of this best-separated triple can exceed 524,288 either. No claim for all triples with maximum distance eight or for incompatible mixtures of more cosets.

A different amplitude rescue also fails for Grassl's singly shortened, singly punctured [40,20,9] built from the same QR42 at the same marks. Squared coordinate amplitudes are the weights. Average over multiplication by residue units on the surviving coordinates 1–40 (this permutes the code); weights then have total t on residues and 1−t on nonresidues. Weight-nine supports with residue counts 3 and 7 both occur, e.g. 40-bit hex `26820b2000` and `388008008e` in increasing coordinate bit order. Their orbit inequalities for normalized distance ≥1/4 force t≤1/3 and t≥3/5, contradiction. Averaging is valid because all codeword weight constraints are linear and invariant. Some bad difference therefore persists for every common amplitude choice, again giving a perfect matching and the cap 2^19 within an affine copy of that carrier. None of these gates improves the record (Carder 1,139,175); do not keep changing a single coset or shared amplitude in the same code.

### 35D: 30 root-normal orthogonal projections of the actual 506,628-point Coxeter–Todd 36D code

Test a different source from the 35D binary and phase carriers. Use the literal final [neutral-reheat compact witness](../verifications/improved/dim36-ct-neutral-reheat/), not the earlier unedited stock. Null one norm-4 Coxeter–Todd root inside just one of its three 12D blocks, then renormalize to squared norm 12. This screen allows an arbitrary subset after projection. It does not allow row-dependent changes or change the other block coordinates.

Reconstruct all 506,628 different literal rows with the witness ancestry, group by the ordered pair of unchanged 12D blocks, and work independently inside each fibre. For original dot d and deleted-block dot products a,b with the norm-4 root, an exact incompatible pair has `x=4d−ab > 0` and `4x²>(48−a²)(48−b²)`. Disjoint conflicting pairs cost one deletion each; if a three-point fibre is a conflicting triangle, it costs two. No claims about inter-fibre compatibility or optimality are needed for these upper caps. The fibre counts by deleted block, zero indexed, are (200367,195632,199778), of which (62965,65176,65038) are nonsingletons. Exact norms and distinct original tuples were checked.

The ten literal roots (same ordering used in all three blocks) and deletion lower bounds by block are:
```text
-1,0,0,-1,0,0,0,0,0,0,0,0: 100311 101559 100277
0,0,0,-1,0,-1,0,0,0,1,0,0: 100535 101884 100345
0,0,0,0,0,0,0,1,0,0,0,0: 100787 101828 100814
0,0,1,-1,0,0,0,-1,0,1,-1,0: 100446 101642 100460
-1,0,-1,-1,0,-1,1,0,0,1,1,0: 100924 102123 100664
0,0,-1,0,0,-1,0,1,0,0,1,0: 100501 101765 100566
1,0,1,0,0,1,-1,0,0,-1,-1,0: 100586 102155 100260
-1,0,0,-1,0,-1,1,-1,0,1,0,0: 100481 101673 100494
0,1,-1,-1,1,0,0,0,1,0,0,0: 100388 102310 100331
-1,-1,0,-1,-1,0,1,0,-1,1,0,-1: 100606 102028 100427
```
All 30 projections cap any subset at 406,368 or lower, short of Carder's 415,364 by at least 8,996. This gives no bound for unsampled directions (even other roots) or for other 36D carriers. Do not repeat a finite rerun of these directions.


### 27D: preserving midpoint tail norm after removing any coordinate of the 28D tail

27D, from pinned 223528 (SHA-256 3556adb1c32b26116bd83df0793e4eca0b007ca1c751da47c50d3e37cb66d5d2). Hold all raw 24D bodies fixed and preserve tail norm after dropping each of the four coordinate axes. For affected midpoints the surviving signed axial tail 4e_i becomes 4√2 e_i, unlike previous raw projection with full row rescaling. An edge joins one affected midpoint and one unchanged midpoint whose raw remaining tails have dot 16 and whose integer body dot ≥42: both new squared norms are 128 and exact comparison 42+16√2>64. The actual replay minimum body dot is 48. For each deleted axis make six disjoint bipartite pools via cyclic ownership of untouched supports {1,2},{2,3},{3,1}; assign each pool by signed axis of affected tail or the owner of untouched signed support. Greedy exact integer scanning in frozen NPZ order produces 3,000 disjoint edges in each pool, 18,000 for each axis, verified by a separate direct pass. Thus at most 33,200 midpoint rows survive, even granting all 172,328 others for free; 205,528 overall <210,108. This holds for arbitrary selection of individual rows, not just complete palette groups; no restriction on non-midpoint placement for the free credit. It says nothing about moving surviving midpoint axes/lengths/head coordinates, oblique projections, or new points not among the candidate midpoint bank. [Replay](norm-restored-coordinate-projection-27d/verify.mjs): run `node verify.mjs /path/to/coordinates28_223528.npz`. No lower-bound record claim.

### 40D: splitting every QR48 fibre by any one common linear bit cannot enlarge the dense layer

Use the same extended QR48 code and fixed first eight erased coordinates as the [QR48 central split](../verifications/improved/dim40-qr-central-split/). Let (H) be the 16-dimensional subgroup of words with zero erased prefix. For **every** hyperplane (K) of (H), choose any union of complete cosets of (K) in the mother code, then erase the eight coordinates and take the ordinary equal-amplitude binary sign image. This includes a global retained coordinate as the extra bit, or any linear functional independent of the eight erased coordinates. The largest such sign layer has **589,824** rows, even before enforcing the sparse layers. This is the old dense-layer size. It does not address unions of different half-fibre orientations, finer partitions, arbitrary nonlinear subsets, or simultaneous changes to the geometry.

Use Gray order to generate all (2^{24}) mother words. The projected code is injective: erasing eight coordinates cannot kill a nonzero mother word of minimum weight twelve. A forbidden difference is a projected word of weight below ten, of which there are **5,970**. At each erased prefix record, in 16 free coordinates, a representative and a basis of the affine differences of the forbidden words. For each of the 65,535 nonzero linear forms on the free coordinates, a prefix containing forbidden words blocks both values of the extra bit exactly when the form is nonzero on that affine span; otherwise the representative gives the unique blocked bit. Adding one of the erased coordinate functionals merely relabels the quotient and does not change the optimum. A clique in the 512-vertex compatibility graph indexes feasible half-fibres. By translation it suffices to search cliques through zero. The [exact replay](qr48-all-linear-half-fibres-40d/verify.mjs) exhausts all 65,535 graphs with a greedy coloring upper bound on each clique-search node (at most 31 nodes per graph). Every maximum is 18, or 18 times (2^{15}=589,824) rows; the old nine complete fibres split into 18 feasible half-fibres. This is a scoped exclusion, not a new lower bound.

### 26D: arbitrary real particle counts, scales, and phases on the existing midpoint rays cannot gain

Keep all 192,080 retained Leech roots and the four pure poles of [Takhanov v0.2](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2). Remove all 8,832 midpoint points. Allow any number of new points on each of the same 4,416 **oriented body rays**: the first 24 coordinates are a nonnegative multiple of its old body, with arbitrary real scale that can differ even within a ray; the last two coordinates are unrestricted. The remaining 296 non-pole additions may be kept. There are at most 8,832 new points in this family. Unlike the earlier uniform-radius packet exclusion, this upper bound does not impose equal radii, regular polygons, fixed rotational phases, or two daughters per ray.

The [exact replay](variable-midpoint-fibres-26d/verify.mjs) uses the compact NPZ SHA-256 35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec and reconstructs the indexed Leech shell, checking every stored midpoint endpoint sum. It finds a retained Leech root of raw dot 64 on every midpoint body. Thus each new unit point has body polar angle θ at least 30° (the old body has squared norm 96 of 128). The four pure poles bound the tail magnitude by 1/√2, so θ is at most 45°. It also finds an exact perfect matching of 2,208 pairs of midpoint bodies of raw dot 64, giving unit body-direction inner product 2/3 in each pair. Only the two ends of one matching edge are used at a time. The inherited incumbent realizes two daughters per ray.

- Same-ray tail directions are at least 90° apart, because the body contribution is at least 1/2. There are at most four points per ray. Four implies all successive gaps exactly 90° and all θ=45°.
- Across a matched pair, admissible tail directions are separated by at least arccos(1/3), which is strictly greater than 67.5°. Indeed (2/3)cosθ cosφ+(1/3)sinθ sinφ is separately concave on [30°,45°] and at least 1/2 at each corner, by substitution. A proposed 3+2 arrangement has at least one same-ray circular gap, hence its five gaps sum to at least 90°+4 arccos(1/3)>360°, impossible.
- A four-point square has a tail direction within 45° of any point on the other ray. The full dot with that square vertex is then at least (2/(3√2))cosφ+(1/2)sinφ>1/2 for φ in [30°,45°], by concavity and the two endpoint values. So 4+1 is impossible. Taking subsets covers every attempted total above four.

The matching therefore prices all proposed midpoint daughters, including all simultaneous changes. It does not rule out new body directions, changing the retained equator or pure poles, or mixed replacements with off-ray banks. The record table stays unchanged.

### 27D: the diagonal pair / equilateral triple trade requires changing nonmidpoint guards

Start from [Takhanov's 210,108-point witness](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1), in raw norm squared 128. A contact pair of old midpoint bodies \(u,v\) has individual squared norms 96 and dot 64. In the three-dimensional tail space replace the two old midpoint pairs by a **new five-row block**. Over \(u\), use body \((2\sqrt2/3)u\) and the three cyclic permutations of \((8/3)(2,-1,-1)\); over \(v\), retain body \(v\) but use tails \(\pm(4\sqrt6/3)(1,1,1)\). Apply any common coordinate sign pattern to both tails if desired. Same-body products are exactly 64, and cross-body products are \(128\sqrt2/3<64\), since the two tail subspaces are orthogonal. Both layers are compatible with all retained equatorial roots (body scale does not increase) and the twelve pure poles (tail products at most 64). This is only a five-for-four geometry on two rays, not a trade in the actual full witness.

The [exact replay](diagonal-triple-pair-banks-27d/verify.mjs) checks every one of the **13,248** existing midpoint bodies against all **300** nonmidpoint rows for all eight distinct sign choices. Every proposed equilateral triple conflicts with at least two of those rows; no jointly rephased block of this type can be kept with all nonmidpoint rows unchanged. For each sign choice exactly **3,072** bodies have exactly two such conflicts. They are partitioned into **84** buckets sharing a pair of blockers, with 72 buckets of size 32 and 12 of size 64. The joint matching check below shows that those buckets cannot pay for themselves under this common-phase trade. The exclusion concerns only the displayed body scales and signed cyclic triple, not arbitrary tail geometry or body directions. No record-table change.

The replay evaluates \(2\sqrt2 G+8m>192\) with signs checked before squaring, where \(G\) is the integer body product and \(m=\max_i(3t_i-\sum_j t_j)\) for the old tail in the chosen sign chart.

**Joint exclusion for exactly the two paid guards.** Fix one common coordinate sign chart. An old body at product \(G\ge46\) from any proposed triangle cannot stay unchanged (maximum cross-tail product is at least \(64/3\)), and cannot carry another triangle (triangle–triangle permits only \(G\le24\)). Thus it must get the diagonal pair or be removed. Two bodies given diagonal pairs in the same chart require \(G\le32\). The exact matching replay finds **32 vertex-disjoint edges** at \(G\ge33\) in the forced set for every candidate eligible after just two guard deletions, across all eight charts. This forces at least 32 old midpoint pairs to be removed even if any number of the legal simultaneous options are chosen. At most 64 triangles are eligible after paying a single fixed pair of guards, so the net change is at most \(64-2\cdot32-2=-2\). The matching is a lower certificate on needed deletions; it does not need to be maximal. The proof covers all subsets of a shared two-guard bucket, but not changing three or more guards, using multiple signed charts at once, or adding a different carrier.

### 34D: root-safe mixed amplitudes on an eleven-support cannot augment the fixed octad layer

Use the 2,013 **complete even-parity** octads of the [391,004-point witness](../verifications/improved/dim34-octad-switches/). Consider any new norm-squared-32 point with seven medium coordinates of absolute value at least 19/10 and four other nonzero coordinates of absolute value at least 1/2, with all amplitudes and signs otherwise arbitrary. This includes the integer (seven 2s, four 1s) layer, which would be compatible with all signed roots independent of its signs.

The distinct five-subsets of the old octads number 112,728. Exactly **2,470** seven-sets have no such five-subset. For every such seven-set and every outside label, an incumbent octad contains that label and four of the medium labels. The [exact replay](root-safe-medium-layers-34d/verify.mjs) checks this directly by increasing-prefix enumeration of all admissible seven-sets, completed five-subsets, and all 27 possible outside labels.

If the new medium support contains an incumbent five-subset, an old signed octad achieves half its dot at least 5·19/10>8 by matching all intersecting signs. If the whole octad is covered and a parity adjustment is needed, there are at least two light entries or else seven medium entries. Flip one lowest-amplitude light among at least two (whose total contribution after the flip stays nonnegative), or one lowest-amplitude medium among seven (leaving contribution at least 5·19/10), respectively. If the medium support does not contain an incumbent five-subset, use any of the four light labels and the corresponding four-medium-one-light intersection. Their contribution is at least 4·19/10+1/2>8. In a fully covered overlap four light entries allow a parity adjustment while keeping their contribution at least 2·1/2. If the octad is not fully covered, a zero entry handles the parity at no cost. The old point's entries have magnitude 2, so the resulting dot is always strictly greater than 16.

Thus no complete bank of this profile can be added with the octads unchanged, regardless of the remaining dense, star, root, and rational layers. This does not exclude changing the octads, more unequal amplitudes, or other support profiles. No new bound is claimed.

### 40D: half-cosets of the 39D body with D4-root phases

A different 40D dense layer from the QR48 cuts above: start from the pinned binary [36,16,10] body of the [834,460-point 39D construction](../verifications/improved/dim39-binary-orthoplex-cosets-834460/verify.cjs). Take a 15-dimensional kernel H of a nonzero linear form on its 16 generator bits. Allow arbitrary sets of complete affine cosets of H in the full 36-bit space, one D4 root direction \((\pm e_i\pm e_j)/\sqrt2\) per bank in four additional coordinates, and body amplitudes two and tail norm four. A common rotation of all phases does not change the argument. This splits the old 65,536-row bodies before selecting phases; not the old full-coset orthoplex argument.

For nine tested forms \(\ell=1,2,4,128,4096,51278,23037,29942,65535\) (mask in original generator order), exact quotient BFS verifies: the only syndrome at distance 10 is \(e\), the nonzero parent-code coset modulo H; no syndrome has larger distance; and \(d(z),d(z+e)\) cannot both be at least 9. Body differences of equal syndrome parity have even distance since every generator is even. The ambient norm squared is 160, so positive phase dot requires body distance at least 9, and an identical phase pair requires at least 10. Within each parity class each bank therefore has at most one positive phase neighbor (difference e). If a phase is duplicated, its two banks differ by e and no other selected phase can have positive product with it in either parity. A phase cannot appear more than twice or in both classes.

For the 24 distinct D4 directions, form the positive-dot graph. Each color class of selected directions induces maximum degree one. Weight each selected direction by one and add one for each globally isolated direction, covering all possible duplicates. The [exact replay](d4-half-coset-phases-40d/verify.mjs) enumerates 13,470 possible single-color sets and all eligible disjoint pairs with a valid pruning bound; maximum weighted count **16**. Hence each of the nine tested kernels gives at most **524,288** dense rows, below the incumbent QR48's 589,824 even before sparse constraints. This is not a global bound over all half-coset forms or freely chosen head directions. For example \(\ell=32769\) has **two** distance-10 syndromes and is outside this exclusion. No new lower bound claimed.

**Two-far-syndrome follow-up and a mixed-radius check.** For the previously open test form \(\ell=32769\), exact replay gives distance-10 syndromes 1023 and 53145. For either difference \(v\), it is impossible that both \(d(z)\) and \(d(z+v)\) are at least 9. Equal-radius duplicate phases are therefore still globally isolated in the positive graph. In one weight-parity class, positive edges can move only by one of the two distance-10 differences, so their connected components are subgraphs of four-cycles. In particular there are no triangles, components have at most four vertices, and vertices have degree at most two. An [extended replay](d4-half-coset-phases-40d/verify-exception.mjs) enumerates all 66,426 color classes obeying these restrictions, then maximizes the disjoint two-color weight including isolated duplicates. The maximum is again 16, even permitting any such color classes rather than requiring their actual syndrome assignment. The largest single-color set has size 8.

Allow additionally short heads with lengths in [0,1] on these same D4 directions, keeping long heads at length 4 and leaving the body unchanged. Two short heads require body distance at least 9 (at distance 8 the body dot is 80, even a head product of −1 cannot reach norm threshold 145/2). In either parity class at most two short heads can coexist: three would require a triangle of distance-10 quotient edges, which does not exist. A short head requires every long head of the opposite parity to be at distance at least 9, so none of those longs can be duplicated, by the simultaneous-distance test. That opposite class has at most eight distinct long heads. Within the short head's parity, another bank can have distance at least 10 at only two positions; at distance 8 a long head has to be the direction exactly opposite the short head (otherwise the dot is at least 80−2>√(160·145)/2). At most two long banks can use that opposite phase. Thus with any short head, its own parity holds at most two short and four long banks; if both parities have shorts the total is at most 12, otherwise at most 14. This excludes the very unequal-radius workaround too, not arbitrary intermediate radii, unfamiliar phases, or other body splits. No record change.

### 26D: importing any extra 27D midpoint ray requires changing more than planar phases

Use [Takhanov's 26D 201,212-point certificate](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2) and [27D 210,108-point certificate](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1), both with squared norm 128. All 4,416 distinct 26D midpoint bodies occur in the 27D certificate, which has 8,832 more. Keep every incumbent 26D midpoint body and both of its antipodal tail rows with squared tail length 32, allowing **arbitrary independent continuous phase changes** to all existing tail lines. Keep the 300 nonmidpoint off-equator rows fixed. An imported ray means an extra 27D midpoint body with a norm-squared-32 antipodal tail pair anywhere in the 26D plane, not an orthogonal projection of the original 27D tail. Then no one of the 8,832 imported rays can be inserted, even if the whole equator is ignored.

Indeed if old bodies \(u,v\) have dot 64, their tail lines must be orthogonal, since both signs occur. For a candidate body \(w\), compatibility would require \(|t_w\cdot t_u|\le64-w\cdot u\) and \(|t_w\cdot t_v|\le64-w\cdot v\). The two squared left terms sum to \(32^2\) regardless of all three phase choices. Thus the candidate is blocked when either right side is negative or their squared sum is strictly less than \(32^2\). In the [exact replay](arbitrary-phase-imported-midpoint-rays-26d/verify.mjs), first use a perfect matching of dot-64 old edges and then the remaining dot-64 edges for the few unresolved rays. This blocks 8,704 candidate bodies. Among the other 128, 112 have a fixed nonmidpoint guard with body product over the limit, so a paired tail cannot help. The final 16 have two linearly independent nonzero guard projections with the body already at the limit, forcing their candidate tail to be zero. Both tests use the actual rational numerators and positive denominators.

This does not exclude deletion of old midpoint pairs, changes in owner/body directions or norms, alternative non-antipodal replacements, or deletions from the nonmidpoint bank. It restricts geometry rather than pricing every possible mixed-bank exchange. No new lower bound is claimed.

### 35D: arbitrary small distortions of whole flat sign cosets cannot replace the dense layer

Consider a different dense carrier: normalized full-support sign centers (s_b=(-1)^b/\sqrt{35}), with each point allowed to move **independently** anywhere within Euclidean distance (1/46) of its assigned center on the unit sphere. Consider a bank that contains all labels from each of some full cosets of one binary linear subspace of dimension at least 15. No assumption about octads, roots, or other layers is needed. Distinct legal points have Euclidean distance at least 1. If their sign labels differ in at most 8 coordinates, their distance is at most `sqrt(32/35)+1/23<1`, since `32*23^2=16928 < 16940=35*22^2`. Thus labels (including repeated-label exclusion) must form a binary distance-9 code, irrespective of the rowwise perturbations.

Binary linear `[35,17,9]` is impossible ([Grassl's bounds, upper 8, following D. B. Jaffe](https://www.codetables.de/BKLC/BKLC.php?k=17&n=35&q=2)). With a 16-dimensional common subspace two full cosets already make a 17-dimensional affine code. With a 15-dimensional common subspace any three distinct cosets have all three pairwise difference cosets of minimum weight at least 9. These are exactly the three nonzero cosets of their two-dimensional quotient span, so adjoining the fourth gives a forbidden 17-dimensional affine distance-9 code. This argument uses only the rounded labels; the forbidden fourth coset need not have corresponding deformed geometric points. Higher-dimensional common subspaces are excluded by taking a 17-dimensional subspace. In all these cases the dense bank has at most **65,536** directions, versus the **131,072**-point incumbent dense layer. This does not exclude unrestricted nonlinear label sets, unions of differently oriented subspaces, incomplete cosets, lower-dimensional common subspaces, or larger rowwise deformations. This is not a global upper bound or a new record.

### 27D: mixing arbitrary equal-amplitude eight-, nine- and ten-coordinate bodies over the full Leech equator

Keep all 196,560 unit Leech minimal roots. Allow arbitrary mixtures of bodies supported on any 8, 9 or 10 of the 24 equatorial coordinates. Each body can have its own equal absolute entry magnitude, arbitrary signs, and any three-dimensional tail. Include zero bodies as a special case in the 8-support class. There is no restriction to one Golay dodecad, one orbit, one radius, or one tail palette. The ceiling is **209,898**, including the equator, strictly below Takhanov's **210,108**. This is an upper bound for the stated carrier, not a construction or a global upper bound.

Every 8-set meets a binary Golay octad in at least six positions; exhaustive exact replay over all 735,471 sets yields 637,560 with maximum intersection 6, 97,152 with maximum intersection 7, and 759 with maximum intersection 8. The same lower intersection bound follows for the larger supports by containment. The signed Leech octad layer contains 128 sign choices of fixed parity on each octad, normalized with entries of modulus 1/sqrt(8). At intersection size 6 or 7 some choice agrees on every overlapping sign. At size 8 it agrees in at least seven positions, giving a signed sum at least six. Thus on any allowed support an equatorial root has dot at least 6a/sqrt(8) with a body of entry magnitude a. Compatibility forces a² ≤ 1/18, hence squared body norm at most k/18 for a support of size k.

For a fixed support size k (not fixed support), normalized signed head products are integer multiples of 1/k. Let r=k/18. For two rows with head product at least s>0 and tail directions of dot c, their whole product is bounded below by sxy+c sqrt(1−x²)sqrt(1−y²), where x,y are body lengths in [0,sqrt(r)]. This is separately concave, so check just the four corners. For (k,s) = (8,1/8), (9,1/9), (10,1/5), all corners exceed 1/2 if c is strictly above 4/5, 8/9, or 7/8, respectively. Zero bodies can be assigned any dummy head, as the same four-corner argument excludes doubling in an angular bin. Thus inside those bins the heads respectively have maximum dot 0, 0, or 1/10. The first two bounds give at most 48 by the orthoplex bound in R^24; the last gives 128 by the Delsarte polynomial (t+1/3)^2(t−1/10), with nonnegative Gegenbauer coefficients in R^24, constant coefficient 1/80 and value 8/5 at 1.

Average over all orientations of an open tail cap with radius half the respective separation angle. Its relative area is (1−sqrt((1+c)/2))/2. At most 48, 48, or 128 tails lie in such a cap, so after averaging and exact integer flooring there are at most 1,870, 3,407, or 8,061 rows respectively. Treating the three classes independently is an upper bound even when they can coexist. Their total is 13,338; one would need 13,549 to beat [Takhanov](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). The bound does not cover nonuniform entries inside a support, other support sizes, or deletion of any Leech roots.

Exact replay (JavaScript, no dependencies):
```js
console.log((()=>{
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((x+(x>>>4))&0x0f0f0f0f)*0x01010101>>>24;};
const poly=0b101011100011, d=[0], g=[];
for(let i=0;i<12;i++)for(let j=0,n=d.length;j<n;j++)d.push(d[j]^(poly<<i));
for(let x of d){let y=x|(pop(x)%2<<23);if(pop(y)===8)g.push(y);}
if(g.length!==759)throw Error(g.length);
const m=new Uint8Array(1<<24);
function masks(a,k){let r=[];function f(i,s,k){if(!k){r.push(s);return;}for(let j=i;j<=a.length-k;j++)f(j+1,s|a[j],k-1);}f(0,0,k);return r;}
for(let o of g){
 let J=[],K=[];for(let t=0;t<24;t++)((o>>t)&1?J:K).push(1<<t);
 m[o]=8;
 for(let s of masks(J,7))for(let a of K)if(m[s|a]<7)m[s|a]=7;
 for(let s of masks(J,6))for(let a of masks(K,2))if(m[s|a]<6)m[s|a]=6;
}
let a=Array.from({length:24},(_,j)=>1<<j), h={}; for(let u of masks(a,8))h[m[u]]=(h[m[u]]??0)+1;
const W={};for(let w of d){let j=pop(w)+(pop(w)&1);W[j]=(W[j]??0)+1;}if(JSON.stringify(Object.entries(W))!==JSON.stringify([["0",1],["8",759],["12",2576],["16",759],["24",1]]))throw Error("Golay enumerator");if(h[6]!==637560||h[7]!==97152||h[8]!==759||Object.keys(h).length!==3)throw Error("8-subset octad coverage");
const checks=[[9n,10n,48n,1870n],[17n,18n,48n,3407n],[15n,16n,128n,8061n]];
for(let [s,t,B,N] of checks){let d=N+1n,u=d-2n*B;if(u<=0||s*d*d>=t*u*u)throw Error("3D cap floor");}
const total=196560+checks.reduce((s,q)=>s+Number(q[3]),0);
if(total!==209898||total>=210108||total<=209884)throw Error("record comparison");
return {h,words:d.length,oct:g.length,total,maxAdd:total-196560};
})());
```

### 26D: swapping whole midpoint cycles across both extra 27D palettes cannot gain while retaining at least 13 incumbent eight-cycles

Use Takhanov's pinned [26D 201,212 certificate](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2) and [27D 210,108 certificate](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). Keep the 300 exact nonmidpoint 26D rows, allow an arbitrary subset of Leech roots, and consider adding paired rays over the 13,248 27D midpoint bodies. A chosen body gets any antipodal pair of planar tails of squared norm 32. Group the bodies by linked original midpoint endpoints; select or drop each full group. Keep at least 13 of the original sixteen eight-body groups, but allow arbitrary simultaneous replacement of the 1,072 four-body groups and free planar phases for **every** retained group. The result is **at most 201,212 points**, no record.

Every endpoint is incident to exactly two bodies and the linked components are four- or eight-cycles; neighboring bodies have dot 64, so their two tail lines must be orthogonal. Thus the tail-line directions of a fully selected cycle alternate between two orthogonal lines, with an arbitrary overall phase. For two cycles, a cross body product at least 48 enforces absolute cosine of their corresponding tail lines at most 1/2. If exact cross products ≥48 occur on both relative parities, this asks for both |cos θ|≤1/2 and |sin θ|≤1/2: the two **entire** cycles cannot coexist, whatever their phases.

Each selected full cycle of size k requires removing its k distinct endpoint roots. The 300 fixed rows already exclude 64 roots outside the original midpoint cycles (all within imported cycles), verified directly against integer or rational source rows. If s of a selected cycle's endpoints are among these prepaid roots, its contribution above the base of 196,560 + 300 − 64 is at most k+s, allowing every remaining compatible root for free. In the 16 imported eight-cycles with prepayments, s=4; elsewhere s=0. The incumbent cycles thus contribute 4 or 8, and every new cycle contributes 4, 8, or 12.

For each of 697 choices dropping 0, 1, 2, or 3 incumbent eight-cycles, discard any imported cycle incompatible with a retained eight-cycle. Use an exact bipartite graph linking every remaining imported k+s contribution (one slot per four points) to the incumbent four-cycles it cannot coexist with. There is a matching covering **all** imported slots, simultaneously across both imported 27D palettes. Maximum eligible slot counts by number dropped are 656, 720, 792, and 865. Each selected imported slot therefore charges a distinct omitted incumbent four-cycle, so no retained bank improves on the original net contribution of 4,416, even ignoring additional conflicts among imported cycles. The verifier checks the matchings directly. This does not exclude taking only part of each cycle, removing more than three incumbent eight-cycles, changing the fixed 300 points or moving the actual 24D bodies. [Replay](whole-midpoint-cycles-26d/verify.mjs) takes the two source NPZ files in dimension order; exact SHA-256 digests are in the script.

### 33D: arbitrary radial splitting of every old dense ray is cost-neutral or worse, even if sparse rows can be dropped

In the pinned [370,556-point witness](../verifications/improved/dim33-root-star-exchange/witness.npz), write each unit dense direction as u with support in the first 32 coordinates. Replace any old dense direction by an arbitrary set of points sqrt(1−t²)u + t e33, with t in [−1,1]. Simultaneously allow arbitrary deletion of old octads, roots and other sparse rows. The new dense rows may have individually chosen real t and no shared geometry beyond the fixed horizontal directions. Then **the total is at most 370,556**, below Carder's 370,576. The fixed quantities below are verified by the [exact replay](radial-dense-pricing-33d/verify.mjs). No assertion for changed horizontal directions or new sparse rows.

Each ray is a semicircle, and any two points on it are at least 60 degrees apart. At most one point of a ray has |t|<1/2. Keep one point per nonempty ray uncharged and charge its other points, all with |t|≥1/2 (if the ray has no small point, choose any one to leave uncharged, with the tie exception below). A charged point with |t|>0.9 is unique per polarity globally since two such points have dot at least 2(0.9)²−1>1/2. By the signed root tests below it can be priced against a missing root.

The witness has 422 complete parity octads containing coordinate 33. A point with |t| in [3/8,9/10] conflicts with an octad row whenever all eight signs match. Its unnormalized octad sum is |t|+7 sqrt(1−t²)/sqrt(32)>sqrt(2): by concavity check endpoints. Exactly one tail polarity can match a given octad support for each horizontal word. Walsh–Hadamard replay of all 131,072 words shows that, for each polarity, only 20 words align with fewer than 120 supports. Call those word-polarity pairs exceptional.

For a nonexceptional charge with |t| in [1/2,9/10], mark every fully aligned octad, at least 120. Two charged points of this kind with the same polarity whose horizontal words differ in ≤10 places are incompatible. Their body product is at least 3/8, and st+(3/8)sqrt(1−s²)sqrt(1−t²) exceeds 1/2 at all four corners of [1/2,9/10]², hence everywhere by separate concavity. Differences in the pinned linear code are even, giving Hamming distance ≥12. If two such charges mark the same signed octad row, seven sign coordinates are fixed. Among binary words on the other 25 coordinates with distance ≥12, at most 96 exist: split one more bit, then apply the orthoplex bound on each 24-dimensional set (dot ≤0). Thus each signed octad is marked at most 96 times by these charges.

An exceptional charge with 1/2≤|t|≤3/5 must have an opposite-polarity point on its ray with |t|>3/8. Indeed, the angular difference for |t|≤3/5 and opposite |s|≤3/8 is <60 degrees (cosine ≥ sqrt(55)/10−9/40>1/2), and another same-polarity point is impossible except the endpoint tie (1/2,1). If there is no opposite point and the endpoint tie occurs, leave the 1/2 point uncharged instead. Mark the aligned octads of that opposite point: it is within [3/8,9/10] unless it is extreme. In the extreme case charge against a matching signed root of the extreme point's polarity instead, as detailed below. In the octad case at least 422−119=303 octads are marked. There are at most 20 such exceptional marks per signed row, because its tail polarity must be opposite the exceptional word-polarity; each exceptional word has at most one moderate charge in that polarity. Thus each marked octad serves at most 116 charges in total, while each octad-priced charge marks at least 120 necessarily dropped octads. They cannot increase the total.

For any point with |t|>3/5, its matching signed two-coordinate root for each of the 32 ordinary coordinates conflicts: the dot is (|t|+sqrt(1−t²)/sqrt(32))/sqrt(2)>1/2, by concavity on [3/5,1]. Of the 64 possible roots per tail polarity, 63 are in the witness, so every such point forces at least 31 dropped roots of its polarity. This prices the exceptional charges with |t|>3/5 (at most 20 each polarity), and each extreme (at most one each polarity). If a moderate exception is instead priced by an opposite extreme that is itself charged, there can be at most one additional charge per polarity from this rule: there is at most one extreme point of that polarity, and it belongs to one horizontal ray (assign a pole to a single ray if needed). In all cases there are ≤22 charges per polarity and 31 candidates per charge, so greedily assign distinct lost roots. Root charges and octad charges use disjoint layers. Every excess replacement is therefore paid for.

### 26D: replacing arbitrary nonmidpoint guards still cannot import more midpoint rays if the original 26D midpoint bank stays fixed

Use the pinned Takhanov [26D 201,212 certificate](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2) and [27D 210,108 certificate](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). Keep all 4,416 26D midpoint rays, including their two actual old planar tail rows. From the 8,832 extra 27D bodies, select an arbitrary subset of rays and give each any real antipodal planar tail of squared norm 32. Drop any of the 300 old nonmidpoint rows and keep any subset of the full Leech equator, permitting **restoration** of old deleted roots. Under these simultaneous freedoms the record **201,212 cannot increase**.

The fixed tails have two orthogonal unit line directions. For an imported body q, maximize its integer body product against old bodies separately on those two axes, getting bounds A and B on its tail's absolute axial scalar products (each capped at 32). A necessary condition is A,B≥0 and A²+B²≥1024. Exactly 128 imported rays pass, 64 of each type (A,B)=(16,32),(32,16); thus their new tail lines lie within 30 degrees of one designated old axis. The endpoints of each imported midpoint are forced dropped (body product 96 with either normalized raw root, cap 64). If two viable rays share an endpoint, they have body dot 64 and the same designated axis, by exact replay. Their tails would have to be orthogonal, but the sector has width only 60 degrees. Thus a kept bank uses an endpoint at most once.

The fixed old midpoint bank removes 4,416 roots. The original 300 nonmidpoint rows account for exactly 64 additional absent roots in the reference witness, all distinct from those 4,416; allowing arbitrary cuts could in principle restore all 64. We simultaneously charge (a) restoration of such a root or (b) using it as an imported midpoint endpoint to a **single distinct** nonmidpoint row. Each of the 64 roots has a matched old row incompatible with both root restoration and *every* viable imported candidate incident to that root, throughout the full 30-degree line sector. For the latter, with absolute dot on the sector axis U and the perpendicular axis V (integer numerator coordinates), the absolute tail dot is at least sqrt(3)U/2−V/2. For nonnegative room h in the body-dot constraint, test 3U²>(2h+V)² exactly; negative room blocks outright. This gives 162 edges in the 64-root/old-row bipartite graph and an exact matching covering all 64.

A selected ray's two new points are priced by its two distinct endpoints. For an initially present root, deleting it pays one point. For one of the 64 already absent roots, the matched old row pays one. The same charge also covers all restored roots, since a root cannot both be restored and serve as an endpoint. This is a true joint pruning and refill bound, not a local no-insertion check. It still assumes the original midpoint directions and tail angles remain fixed and does not permit new nonmidpoint rows. [Replay](guard-priced-transplants-26d/verify.mjs) takes both source NPZ files in dimension order; hashes are pinned.
