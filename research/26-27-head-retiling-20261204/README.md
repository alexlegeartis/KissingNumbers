# Head retiling and continuous tail obstructions in 26D and 27D

4 December 2026. **No new kissing-number lower bound.** The two exact new configurations attain, but do not exceed, [Takhanov's 201,212 in 26D](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2) and [210,108 in 27D](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). They differ from those configurations even up to orthogonal congruence. This campaign also settles the previously unresolved wider finite trade pools. None of its obstructions is an upper bound on the unrestricted kissing numbers.

## Two different packings at the benchmark sizes

I retiled the axial heads using orthogonal signed-tetrad bases in different coordinate partitions. On each signed axis the new 48-point body code is still an orthoplex, but it does not have to inherit any of the old rows. I chose the frames independently on the two signs of an axis. The midpoint bank, equator, pure poles and rational stock are unchanged. The change replaces **128 actual points in each dimension**.

| Dimension | Total points | Unpaired before | Unpaired after |
| --- | ---: | ---: | ---: |
| 26 | 201,212 | 284 | 396 |
| 27 | 210,108 | 180 | 292 |

Unpaired means that the antipode is absent. Its count is an orthogonal invariant, so each new packing is noncongruent to its benchmark. The replay counts the rational part in 26D and checks that none of those rational points could equal an integral antipode. [verify_witnesses.py](verify_witnesses.py) checks every changed pair against the unchanged source and the other changed points. The pinned source supplies the unchanged pairs. The two small coordinate deltas are [26D](data/retiling26.npz) and [27D](data/retiling27.npz).

## The full mixed-bank trade, without any deletion budget

The donor pools include the previously unresolved [21,552 and 24,592 rows](../26-27-shell-redesign-20261204/README.md), plus new sign orbits on the 16-coordinate complements of Golay octads. There is no assumption that a whole orbit must be kept. The final pools contain **35,280 rows in 26D** and **33,648 in 27D**. These are literal finite coordinate banks, not counts of potentially available directions.

1. In squared-norm-128 coordinates, call a point axial if its only nonzero tail is one signed coordinate of magnitude eight. All points over one such signed axis have body norm eight, and their mutual body dots are nonpositive. There are at most 48 such points in 24 body dimensions. For a short proof, write their normalized Gram matrix as $G$. Then $\operatorname{tr}(G^2)\leq 2N$ because $u^2\leq -u$ for every off-diagonal entry and the sum of all entries of $G$ is nonnegative. Rank gives $N^2/24\leq\operatorname{tr}(G^2)$. The source already has a full 48-point orthoplex over every signed axis. Thus even letting every axial point change cannot make the axial count larger.
2. For every other donor I assign integer weights to actual, **nonaxial** blockers in the original configuration. The weights on each donor sum to 1,000,000. For each blocker I compute the exact maximum weight over all mutually compatible neighboring donors, including combinations across the original shape families. The largest such local weight is 653,117 in 26D and 981,292 in 27D, both below one unit. Thus any compatible collection of nonaxial donors costs at least its count in deleted nonaxial source points. No axial deletion pays a charge in this step.

Together these two arguments exclude a strict gain from **any subset** of either mixed pool, with arbitrary original deletions. The verifier checks the actual conflicting dot on every used edge, including rational numerator comparisons in 26D. It does not need to assume that the given set of blocking edges is complete. [26D bank](data/bank26.npz), [27D bank](data/bank27.npz), [exact replay](verify_trade.py).

## Full tail-angle search at fixed body radius

I then removed the full axial and pure-pole banks from the constraints, retaining **only the midpoint rows** as guards. Instead of testing a finite angular grid, the search allows any real tail of squared norm 16 in Leech norm-32 coordinates. The bodies have squared norm 16. The exact result is that every compatible tail in the three tested body families still lies on a signed coordinate axis.

| Body family | Distinct bodies per dimension | 26D nonaxial tails | 27D nonaxial tails |
| --- | ---: | ---: | ---: |
| Even signs on the complement of any Golay octad | 24,870,912 | 0 | 0 |
| Any signed four-coordinate support of magnitude two | 170,016 | 0 | 0 |
| One signed coordinate of magnitude four | 48 | 0 | 0 |

These bodies themselves clear the intact Leech shell. For the 16-sign family, the projection of any Golay word onto the complement of an octad has even weight, so its Hamming distance to an even-sign candidate there is either zero or at least two. A long shell row has dot at most 16 at distance zero and at most $16-2\cdot2+4=16$ otherwise. Sparse and even-octad roots are checked by support sums. The last two families clear all shell types by their maximum possible weighted support sum.

The angular test is exact. Use midpoint coordinates of norm squared 128 and a candidate body $p$ of norm squared 16 in the half-scale. Each literal midpoint line has both tails $\pm4n$ over the same list of bodies, with $n$ a signed coordinate pair of magnitude one. Let $B_n$ be the maximum of $p\cdot b$ against its midpoint bodies in their recorded scale. In the half-scale candidate tail coordinates the constraints are $|n\cdot u|\leq 32-B_n$ for $u=4t$ with $\|u\|=16$. The feasible polytope is centrally symmetric. If all $B_n\geq16$, it is contained in the standard pair-sum polytope $|u_i|+|u_j|\leq16$, whose only points on the radius-16 sphere are the signed axes. In three dimensions this follows by writing the largest coordinate magnitude as $a$. For $a\leq 8$ the squared norm is at most 192. For $8\leq a\leq16$ it is at most $a^2+2(16-a)^2$, a convex function with endpoint values 192 and 256. Equality at 256 requires $a=16$ and the other coordinates zero. Otherwise the replay enumerates every rational vertex of the smaller test polytope by solving independent signed constraints, rejects violations, and compares squared norms to 256 using integers. A nonaxial intersection would require a vertex strictly beyond the sphere or a nonaxial vertex on it. Convexity, and strict convexity at equality, justify this test.

The initial screening uses explicit 64-element Golay sign subgroups with invariant midpoint subsets of 8,192 rows in 26D and 24,832 in 27D. Invariance and symmetry are reconstructed directly from the pinned input. The exceptions from the invariant screen are expanded to all sign images and tested against **the entire** midpoint bank, including rows not in the invariant subset. All exceptions close. This proof excludes these fixed-radius integer bodies at **every real angle**, even when every auxiliary head and pole is removed. It does not exclude other body shapes, changes to the midpoint rows, or variable body-to-tail ratios.

## Out-of-scope constructions tried

- **Norm-six alternatives at shorter axial latitudes.** I enumerated all 16,773,120 norm-six Leech body rows using their doubled-integer coordinate shapes. For each signed axis I tested three ratios of axial tail length to that body scale, $5$, $11/2$ and $39/7$. The whole integer axial bank was free to change. None of the candidates clears the other integer source rows. This addresses those three radii only.
- **New irrational body directions from the actual exterior.** Cutting-plane searches allowed both varying transverse lengths and genuinely nonaxial phases. I took the strict-margin survivors, expanded through the midpoint-core sign actions, and tested one-, two-, and three-donor insertions with the affected axial rows refilled from the independent per-axis menus. The nonpaired refill was heuristic. The 26D run tested 93,263 such partial pivots (no gain). In 27D the 468 strict-margin clone candidates blocked between 42 and 51 existing heads or poles each, and none of the sampled small combinations cleared the initial pole-count gate.
- **Direct attempts to restore omitted Leech roots.** In 26D all 64 non-midpoint omissions are blocked by rational chamber points and none by an integer nonmidpoint. I targeted each omission on two independent 104-point kernel baselines, with up to six additional chamber rows released, using new continuous directions. The 27D experiment opened endpoint neighborhoods in the full linear span of the old pairs plus extra directions, rather than holding a square center fixed. Neither sampled search produced a strict gain. Numerical searches at nonconstant native-fibre radii and two adjacent rotated head frames also did not produce witnesses.

These outcomes point away from another phase-only search. A possible remaining route is to change the bodies of the midpoint guards together with the axial banks, or to construct a genuinely new low-latitude family with a source other than the tested signed carriers.

## Replay

Python needs NumPy. Build the C++ searches with `g++ -O3 -std=c++17 -fopenmp`. Keep assertions enabled and pin compute workloads as specified in [AGENTS.md](../../AGENTS.md). Use a new scratch directory `RUN`. Download the [pinned 26D input](https://raw.githubusercontent.com/k-nic/KissingNumbers/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d26_certificate.npz) as `CERT`. The 27D source is already in this repository. Both are authenticated by the existing loader.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8
python -B verify_witnesses.py --certificate26 "$CERT" --output "$RUN/witnesses"
python -B verify_trade.py --certificate26 "$CERT"
python -B prepare_midpoints.py 26 "$RUN" --certificate26 "$CERT"
python -B prepare_midpoints.py 27 "$RUN"
g++ -O3 -std=c++17 -fopenmp tail_poly.cpp -o "$RUN/tail-poly"
"$RUN/tail-poly" "$RUN/poly26_octad.in" 1 0 "$RUN/poly26_octad_exceptions.bin"
"$RUN/tail-poly" "$RUN/poly27_tetra.in" 0 0 "$RUN/poly27_tetra_exceptions.bin"
g++ -O3 -std=c++17 -fopenmp norm6_bank.cpp -o "$RUN/norm6"
"$RUN/norm6" "$RUN/norm6_26.in" 2 "$RUN/norm6_26_odd.bin"
```

For the tail-polytope check use argument `1` for the even-sign octad-complement family and `0` for the other two families. In the norm-six replay run parts `0`, `1`, and `2` for each dimension to cover the full shell. [Machine-readable results](results.json) distinguish exact, witnessed, and heuristic outcomes.
