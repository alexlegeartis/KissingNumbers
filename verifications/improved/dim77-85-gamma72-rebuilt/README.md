# Signed Γ72 layers in 77–85 dimensions

These lower bounds replace nine withdrawn configurations. The comparisons
are the strongest remaining entries **in the same dimension** in the
repository on 29 December 2026. They are the APN coupled-tail configurations
in 77–80D and the APN configurations with an additional norm-four layer
in 81–85D. No optimality or independent literature priority is claimed.

| Dimension | Kissing points | Gain over unaffected construction | Change from withdrawn total |
|---:|---:|---:|---:|
| 77 | **6,223,271,272** | +36,944 | -106,720 |
| 78 | **6,226,890,880** | +319,408 | -252,920 |
| 79 | **6,232,802,362** | +654,308 | -636,036 |
| 80 | **6,244,313,936** | +1,006,696 | -1,804,784 |
| 81 | **6,250,494,041** | +15,835,097 | -1,068,937 |
| 82 | **6,265,582,615** | +27,171,123 | -3,519,923 |
| 83 | **6,274,331,394** | +31,794,870 | -4,503,402 |
| 84 | **6,288,711,741** | +41,547,829 | -3,932,291 |
| 85 | **6,300,121,943** | +48,272,559 | +2,800,833 |

The [extended selections](../dim77-84-gamma72-extra-triples/README.md) now give larger
configurations in 77–84D. This package remains the 85D certificate
and supplies the checked geometry for the extensions.

## Reproduction

Run in this directory with Python 3.10 or later, NumPy and SymPy.
Keep the sibling directory `dim73-82-gamma72-depth6-lattice` intact.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py
python3 -B test_verify.py
```

[verify.py](verify.py) reconstructs the Leech frame, checks the selected
points from [witness.npz](witness.npz) and compares the resulting counts
with [claims.json](claims.json). No optimization, external data, GPU or
compiled search program is needed. [test_verify.py](test_verify.py)
checks the nine old counterexamples, sign changes and boundary cases.
The historical witness check is in the full repository under
`research/gamma72-distance-20261229/check.py`.

## What failed

Use squared norm 8 for every point. The product limit is 4. In a pair
of 6+6 rows the first signed Leech block can be identical. In the nine
examples the second blocks have squared norms 6 and product 2. Their
squared distance in the raw Leech metric is 12 − 2·2 = 8. The horizontal
metric divides all raw products by two. With tail product 1, the full
product is (6 + 2)/2 + 1 = 5, or **5/8** after normalization.

The old conflict test looked for absolute product 4. For a common block
and a positive tail product, the distance test must reject every signed
product **above 0** between the remaining norm-six blocks. For the
remaining norm-eight blocks the threshold is **2**. The new checker
applies these tests to the signed representatives. This leaves both
opposite signs available whenever they are compatible.

## Horizontal geometry

The [parent](../dim73-82-gamma72-depth6-lattice/) identifies the lattice
of [Nebe](https://arxiv.org/abs/1008.2862v3) with a sublattice of three
Leech blocks, with half the sum metric. We use its published minimum 8
and 6,218,175,600 minimal vectors, and the same Leech lattice facts as
the parent. The code checks the integral change of coordinates, the
Leech roots, the two complementary totally singular label spaces and
the syndrome description. It does not enumerate the 6.2 billion
equatorial points.

Write the two binary labels of block i as Aᵢ and Bᵢ. Addition of labels
is XOR. The following three labels specify a coset of Γ72.

    (A₁ + A₃, A₂ + A₃, B₁ + B₂ + B₃)

The kernel is Γ72. For nonzero A label i, let M(i) be the 24 B labels
of norm-four root lines. They give an orthogonal frame. Indeed two
distinct lines in that list have a nonzero B-only difference, whose
raw minimum is 8, for either choice of signs.

Take a plane K with nonzero elements a, b and c = a + b. The first
color has block labels (h + a, h + b, h) for a free h. The other two
colors cyclically permute these coordinates. Their syndrome pairs are
(a,b), (c,a) and (b,c). Any two add to the third. The checker verifies
that every element of M(a), M(b) and M(c) annihilates K under the
Leech pairing modulo two.

Choose the total B label t from the following set Q.

    Q = K⊥ minus the union of M(i) + M(j) for distinct nonzero i,j in K.

There are **338** offsets, including a 7-dimensional subspace H with
128 elements. For a nonzero color a vector needs at least two blocks.
With only two, their A labels are two different nonzero elements of K.
Membership in Q excludes raw norm 4+4. Orthogonality excludes 4+6,
since a norm-six block pairs its A and B labels to one. Thus the
horizontal minimum in each such coset is at least 6.

The old subspace supplied 384 color and offset pairs. Using Q gives
1,014. This lets us assign 420 tail lines in 84D and 577 in 85D to
distinct pairs. Respectively 36 and 193 are outside the old subspace.
The sum of two elements of Q can fall outside Q. The extra comparisons
needed for these sums are described below.

## Layers

* Keep the entire equatorial minimal shell.
* For every signed tail u of squared norm 2 use the pure point (0,2u).
  Also use selected points (v,u) of horizontal squared norm 6. Their raw
  block profiles are 4+4+4, 6+6 and 4+8, padding by zeros.
* Additional tails x have squared norm 4. For each x use all 144 points
  (w,x) over a B-only phase (0,0,t) with t nonzero in H. There are
  three choices of block and 24 lines of norm 8 with both signs in that
  block. The parent certifies the count.

The verifier checks tail inequalities exactly using integers and the
sign of a single quadratic radical. Distinct u have product at most 1,
distinct x have product at most 2, and |u·x| is at most 2. Two distinct
x at the same phase have nonpositive product. All tails fit in the
stated dimension by coordinate count or the verified linear relations
for 77–79D. These bounds handle every comparison involving a pure point.
The coset minima give clearance from the equator. Two B-only phases
differ by a coset of horizontal minimum 4, or by Γ72 if they agree.
This handles all additional tails, including identical horizontal points.

For an additional tail and a mixed one the horizontal squared distance
must be at least 6. This follows from closure of H for mixed offsets in H.
Outside H we omit 4+8. A failure would require raw differences 4+4 and
one unchanged block, since 4+6 is still impossible. A 4+4+4 row cannot
share a block with the singleton of norm 8. A 6+6 row would leave at
least one norm-six block unchanged by subtraction of the singleton,
so the difference cannot have profile 4+4.

## Checking mixed points

In one coset, distinct horizontal points differ by Γ72. If horizontal
points coincide, the two tails must be opposite. The masks check this
explicitly. For distinct cosets the horizontal squared distance is at
least 4. With nonpositive tail product this suffices. For positive
products, a distance below 6 is the only possible obstruction.

**Same color, distinct offsets.** A B-only difference of raw norm
below 12 changes just one block. Indeed all three A labels of the
difference agree. A nonzero common label would require all three
blocks, and a nonzero block at A = 0 has norm at least 8. The single
changed block must have the same norm in both rows. Thus the occupied
positions and the profile agree.

* For triples, `triplet_conflicts` matches the free label h and two
  B labels. Distinct lines in the remaining frame are orthogonal,
  giving raw distance 8. The representative includes all eight signs.
* For 6+6, `check_shared` groups by either signed block and checks
  the product of the other blocks. For 4+8, it considers both signs of
  the root together, and each sign of the norm-eight component separately.
  If that component agrees, different roots with the same A label are
  already an obstruction. The frame coordinates are integral inner
  products with an orthogonal norm-eight frame. The raw product is their
  dot product divided by 8. Matrix products using binary32 are exact
  here because the sum of absolute products is bounded below 2²⁴.

**Different colors.** The difference has the third color. With two
offsets in H its minimum is at least 6. Otherwise a raw norm below 12
would require two root differences and one unchanged block. In that case
each changed A label of the difference lies in K and each changed B
label annihilates K. The B restrictions to K are consequently preserved
block by block.

* In a 6+6 row both occupied blocks have the same nonzero restriction,
  with kernel in K generated by the omitted label. For a fixed zero
  position the three colors have different omitted labels. A 4+8 row
  has zero restriction everywhere. A 4+4+4 row cannot share any block
  with a 6+6 row. These observations exclude every case involving 6+6.
* A 4+8 row occurs only over H. To share a block with it a triple must
  have a root with A label in K. This requires h = c. All such triples
  are excluded outside H.
* For two triples, `cross_conflicts` enumerates each possible common
  root line. Its position determines the other free label. Each of the
  remaining two pairs of roots must have absolute product exactly 2
  for some signs to give a root difference. The code builds this list
  from the actual Leech products and tests both selected masks for
  every positive tail pair in cyclic color order.

## Data layout and search

The witness gives the label bases, plane, H, and Leech frame coordinates
for norm-six and norm-eight representatives. The checker recovers the
integral Leech coordinates and checks all norms and labels. For each
dimension d, the entries prefixed by `d_` use the following conventions.

* `a,b,k,w` encode rows (a + b√k) with diagonal metric w, rescaled to
  norm squared 2. The second half is the negative of the first.
  `x,phase` encode the additional tails rescaled to norm squared 4
  and their indices in H. Their diagonal weights are 1 except in
  82D where they are 3/w coordinatewise.
* `address` is 338 times the color plus the index in Q, ordered with H
  first. The three selection arrays use little-endian bit order.
* `triple` selects from 13,824 rows per offset sorted by h and the three
  B labels. Each bit contributes eight points. `double` indexes three
  pairs of occupied positions, 1,024 choices of B label and four signs.
  Each bit contributes one point. `mixed` indexes six ordered pairs of
  positions, 24 roots, 24 norm-eight axes and two signs. Each bit
  contributes two points. The resulting total is the equatorial count
  plus the three contributions, the number of signed u and 144 times
  the number of additional x.

The vertical coordinates reuse D5, E6, E7, E8, P9a, Ganzhinov, Bianchi
et al., Best and Zinoviev–Ericson tail data from the earlier repository
experiments. All coordinates and all necessary tail tests are included
here. The old horizontal selections and their proofs are unnecessary.

The search swapped assignments of offsets and minimized the number of
rows lost to conflicting pairs. It grouped triples by h modulo K, used
low-degree selections and degree-two reductions, and improved the signed
selections by local exchanges. The certificate is the final selection.
The verifier neither reruns the heuristic nor assumes it found an optimum.
