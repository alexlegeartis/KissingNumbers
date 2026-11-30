# Negative results and search gates for kissing lower bounds
30 November 2026. These are scoped exclusions, not upper bounds on kissing numbers. Separate exact exclusions from runs that merely found no witness. No record table is changed.

## Exact exclusions

### 26D: changing pure transverse heads while keeping axial body directions

Against [Takhanov v0.2](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2), the old four axial banks include 16 body directions with four copies and 64 with two (the perpendicular axial banks overlap on 16, not 48). With six pure heads the head plane is a regular hexagon. Each other point has transverse norm at most `1/sqrt(3)` in unit normalization. For two points on the same oriented body ray, the body dot is then at least 2/3; they need a transverse dot at most -1/6, so the normalized transverse directions meet at angles of at least 120 degrees. At most three copies per body ray remain, costing at least 16 old axial points for two new heads.

For five pure heads with largest cyclic gap no greater than `g=acos(-1/16)` (~93.58 degrees), the same loss of at least 16 applies. Indeed the transverse norms are at most `R=sqrt(8/15)`. For a pair on one body ray the full dot is `sqrt(1-a²)sqrt(1-b²)+ab cos(theta)`; its minimum on `[0,R]²` is at a corner by separate concavity. Thus every allowed pair of transverse directions is at least `pi-g` apart. If four copies exist, each of the four has an adjacent one within angle g. If its transverse norm were at most `sqrt(2/5)`, the corner bound for that pair would give a dot of at least `sqrt(7)/5-1/(20 sqrt(3)) > 1/2`, impossible. Hence all four directions must occupy head gaps wider than `acos(1/4)>75 degrees`. There are at most three such gaps because the fifth gap is at least 60 degrees, and no such gap can hold two of these directions: their eligible angular interval has length at most `g-acos(1/4)<pi-g`. This excludes the five-head replacement within that gap cap on the fixed body stock, not large-gap heads or new body directions. The [algebraic 26D tie](https://github.com/alexlegeartis/KissingNumbers/commit/e74d35257e390dca99bf97e9dba4f171a3980257) is separate.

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

## Finite searches that did not improve the bound

- **27D, fixed-incumbent triangle trines.** On the pinned Takhanov v1 stock, a bounded test used 508 seeds and 12,188 admissible triples of omitted, pairwise contacting Leech vectors. All eight signed orientations were tested for the 10,331 triples with at most two compulsory blockers; none permitted a strictly positive three-point trade. This was a sampled family, not all triples or arbitrary matching. Do not rerun these orientations with the same seed selection as a new idea.
- **34D, one weighted 32-point bank.** The norm-32 pattern with heavy coordinate 0, middle coordinates 10,22,26,28,29 and unit coordinates 5,17,21 can replace 16 stars if the octad count remains constant. On the tested incumbent it instead conflicts with four octads (indices 729, 852, 1473, 1582 in that stock). Exact support enumeration found no four-octad refill with the rest held fixed and no repair when one additional octad was allowed to move while preserving the surviving stars and heads. This does not rule out a new carrier, a different support, or simultaneous changes of more layers. The hypothetical 391,020 was never a witness.

## How to continue without repeating this work

Record the source commit, the freely variable layers, the finite candidate family and the objective (additions **minus the union** of deletions) before running a search. Reject an entire family analytically when its best possible count cannot beat the same-scope comparator. For a surviving 27D family, let omitted Leech endpoints be decision variables rather than fixing the incumbent's holes: activating a packet activates all of its forced omissions once, and the packet and midpoint choices must satisfy their mutual geometric conflicts. A numerical optimizer can propose a witness; only a complete exact replay certifies it. Do not treat an unsuccessful search with a capped neighborhood as impossibility outside that neighborhood.
