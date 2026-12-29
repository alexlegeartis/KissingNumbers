# Extra signed triples over Γ72 in 77–84 dimensions

All eight lower bounds exceed the figures withdrawn on 29 December 2026.
The comparison columns give the increase over the first corrected
[Γ72 construction](../dim77-85-gamma72-rebuilt/) and the margin over
the invalid historical figure. The latter is only a numerical target.
The 85D entry stays with the first correction.

| Dimension | Kissing points | Gain over first correction | Above withdrawn figure |
|---:|---:|---:|---:|
| 77 | **6,223,602,120** | +330,848 | +224,128 |
| 78 | **6,227,401,200** | +510,320 | +257,400 |
| 79 | **6,233,904,106** | +1,101,744 | +465,708 |
| 80 | **6,246,307,680** | +1,993,744 | +188,960 |
| 81 | **6,252,789,569** | +2,295,528 | +1,226,591 |
| 82 | **6,270,956,424** | +5,373,809 | +1,853,886 |
| 83 | **6,279,504,178** | +5,172,784 | +669,382 |
| 84 | **6,292,855,461** | +4,143,720 | +211,429 |

## Replay

Run the following commands in this directory. The replay uses Python
3.10 or later, NumPy, SymPy, and a C++17 compiler with OpenMP. It also
uses the two sibling packages `dim77-85-gamma72-rebuilt` and
`dim73-82-gamma72-depth6-lattice`. One run checks all eight dimensions.
The compiler defaults to g++ and can be selected with `CXX`.

```sh
python3 -B test_verify.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8 python3 -B verify.py
```

[verify.py](verify.py) reconstructs the parent geometry and the selection
encoded in [added.npz](added.npz). It builds [check.cpp](check.cpp) in a
temporary directory to check the cross products. It then compares the
counts to [claims.json](claims.json). [test_verify.py](test_verify.py)
tests exact rounding at the boundary, the 10-dimensional tail code, and
two kinds of malformed input. No search program or precomputed adjacency
list is required.

## Why these additions are possible

The first correction used a kissing code of short tails. Each tail u
has squared norm 2. A mixed point (v,u) has horizontal squared norm 6.
Previously distinct tails had product at most 1. We can put a new tail
closer to an old one if the chosen horizontal points are farther apart.
That allows a large number of new directions with only a few selected
points in each.

Horizontal space consists of three Leech blocks with half the sum
metric. Give every complete point squared norm 8. For two mixed points
with tails u and w, let R be the sum of the three **raw** Leech
products. The exact inequality is

    R/2 + u·w ≤ 4,    or equivalently    R ≤ floor(8 − 2u·w).

Every new horizontal triple consists of three Leech roots of squared
norm 4, with all eight independent signs. When either point belongs to
a new triple, the largest possible R is the sum of the three absolute
products. The verifier uses this worst case, including comparisons
with previously selected points whose signs were chosen separately.
Two different points of a single orbit already differ by a sign on
at least one root, giving squared distance at least 8.

## What stays in the construction

The equator consists of the 6,218,175,600 shortest vectors of
[Nebe's Γ72](https://arxiv.org/abs/1008.2862v3). Its minimum and shell
size, and the same Leech lattice facts used by the
[frame certificate](../dim73-82-gamma72-depth6-lattice/), are inputs.
The checker reconstructs the integral frame and root lines. It does
not enumerate the entire equator.

Except in 82D we keep the three mixed profiles 4+4+4, 6+6 and 4+8,
and the pure points (0,2u) of the first corrected construction.
We omit the old additional layer with tails of squared norm 4.
Each new mixed point has product at most 4 with the pure points by
Cauchy–Schwarz. No new pure points are assumed.

In 82D we rebuild all three mixed profiles on 500 signed directions
in ten dimensions. Start with the vectors ±2eᵢ and every choice of
four signs on the blocks of a Steiner quadruple system on ten symbols.
Its 30 blocks cover all 120 three-subsets exactly once. Dividing by √2
gives squared norm 2 and pairwise products at most 1, checked directly.
The 20 axes with signs and 480 support vectors replace the 510 directions
of the first correction. This choice yields more compatible additional
triples. The earlier 82D points are not counted a second time.

The first correction's verifier checks the retained profiles, including
signed products for both changing norm-six blocks and changing norm-eight
blocks. The comparison to the equator uses exactly the same coset depth
criterion for each newly represented coset. In the two complementary
binary label spaces let Aᵢ and Bᵢ be a root's labels, M(a) the B labels
of roots at A label a, and addition denote XOR. Write

    a = A₁ + A₃,    b = A₂ + A₃,    t = B₁ + B₂ + B₃.

The three nonzero labels a, b and a+b are distinct. The verifier checks
that t and each of the M labels for those three classes annihilate the
plane they span. It also verifies that t lies outside M(i)+M(j) for
distinct nonzero plane labels i,j. Thus no vector in this coset has
raw norm below 12. A single block is impossible. The exclusion of
M(i)+M(j) rules out 4+4, and the odd pairing of the labels of a
norm-six block rules out 4+6. This gives horizontal squared distance at
least 6 from every equatorial point. The new triples may use many
different planes, and their mutual distances are checked separately.

## Exhaustive product checks

The proof uses the following partition of all pairs involving a new orbit.

* Different Leech root lines have absolute product at most 2. The checker
  verifies this from their integral frame coordinates. When two triples
  share a line in the same position, an inverted index selects the pair
  for a full product test. All occurrences are included, even on different
  tails with exactly the same horizontal triple.
* For triples without a common line the sum is at most 6. With a limit
  of 5 the only possible violation has three products of absolute value 2.
  Three exact membership tests cover these pairs. With a limit of 4 the
  checker calculates every product. These cases include two additional
  triples on the same tail.
* A root has absolute product at most 3 or 4 with a Leech vector of
  squared norm 6 or 8, respectively, by the Leech minimum. New root labels
  lie outside the original plane, so no new root line equals a root of
  an old 4+8 point. The sum for either two-block profile is therefore
  at most 6. The code checks every occupied pair of blocks for every new
  tail whose limit is 5. All new-to-old limits are at least 5.

The only quadratic radical needed for these additional tests is √2 in
83D. The checker compares integers after rounding with the integer square
root, including the case of negative radical coefficients. The frame
products are accumulated as integers with a common scale of eight.

## Witness and search

For each dimension d, `d_orbits` gives three root line indices and one
tail index per row. Root index 24a+j denotes the j-th root line ordered
by B label at A index a, with indices starting at zero. Tail coordinates
are the rows of `d_tails` divided by 2 in 77–80D and by √2 in 81–84D.
The first three dimensions use the verified coordinate subspaces of
the earlier construction. The separate `82_base` array is divided by √2.
The remaining 82D arrays use the address and bit-mask conventions of
the first correction.

The search first filtered candidate triples against the occupied earlier
profiles. It formed a graph on the survivors with edges for incompatible
pairs. Low-degree selections, reductions at degree two and exchanges
gave the selected independent sets. In 80D, 82D and 83D the search added
further triples from other planes, keeping the previous selection fixed.
The certificate is the final list of orbits. Its validity is independent
of the search heuristic. No optimality or independent literature priority
is claimed.
