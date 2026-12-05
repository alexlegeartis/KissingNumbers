# Contracted projection seams in 27D

5 December 2026. **No new lower bound.** The comparison remains [Takhanov's 210,108-point 27D code](https://github.com/k-nic/KissingNumbers). The main positive results are exact seams within the contracted layer, including 28 rows per projection in two strongly interacting classes and 22 in four weaker classes. They clear the dense exterior, but not the incumbent's remaining fibre layer. A separate exact peripheral search found a different full 210,108-point packing by replacing 96 head points.

## Checked contracted modules

The fixed exterior here consists of the 122,880 heavy Leech roots, 4,320 pure Barnes–Wall roots, and 12 poles. The other native fibres, the pure `E8` roots, and the other original additions are **not** fixed in this test. The complete unchanged exterior has 127,212 points. This is smaller than the full benchmark.

Use the 4,320 original norm-eight projection vectors `w` in 16 dimensions. There are 135 classes of 32 projections, each sharing an eight-dimensional body frame. For each new row in a chosen projection fibre take a projection parallel to `w` but with independently fitted radius, and an 11-dimensional residual. Different radii were permitted across sites or across individual rows. Optimization allowed independent signs, changed actual 16-dimensional centre directions in separate trials, and priced each remaining literal Leech guard at its new centre.

- [Two interacting classes, 1,536 changed rows](data/two_classes_1536.npz). Classes 0 and 65 have 128 projection pairs at raw inner product 32. Both have 24 rows at all 32 sites. The exact ray proof checked **196,576,512** pairs involving new rows, with no violations. The module plus the stated exterior has 128,748 points.
- [The same two classes at 28 rows per projection](data/two_classes_1792.npz). Giving individual signed pairs separate radii and reoptimizing the entire seam produces 1,792 checked rows. The exact proof checked **229,568,640** pairs involving the new rows. This is +512 relative to the 1,280 old rows inside those two classes only.
- [Four classes at 22 rows per projection](data/four_classes_2816.npz). Classes 0, 31, 34, and 50 have no raw product-32 edges between classes. Their product-16 interfaces do still bind. The 2,816 new rows pass **362,192,512** exact changed-pair comparisons. A second replay checked all **8,453,575,378** pairs of the 130,028-point module-plus-exterior code. The nominal gain inside these classes is +384 relative to the 2,432 old rows.
- [One class at 32 rows per site](data/one_class_1024.npz). Its 1,024 new rows pass **130,788,864** exact changed-pair comparisons with the same exterior. This increases the standalone class capacity well beyond the initial 768-point test. It is not a full packing improvement.
- [The 768-point initial class](data/start_768.npz) records the first test rays in their local residual frame, the unscaled projection vectors and the scaling. It is the seed for the experimental solver rather than a requirement for checking the other two witnesses.

The verified numeric candidates were rounded to integer *directions* and then checked by signed integer inequalities, not accepted on a floating-point tolerance. A direction `a` denotes `a/||a||`. For two such rows a positive dot is allowed exactly when `4(a·b)^2 <= (a·a)(b·b)`. The compiled checker uses 128-bit integer products. The fixed prefix is independently valid because it is a subset of the Leech shell together with its orthogonal cuboctahedral poles.

## The actual price of keeping the legacy stock

Putting the first checked two-class module into the original packing replaces 1,280 rows in the selected classes, but also forces **79,139 additional deletions**. Those include rows in **all 133 remaining native classes**. Against the 208,876-point clean scaffold with the old native layer, it still forces 78,130 outside deletions. The higher-density two- and four-class modules force 81,030 and 80,178 additional deletions, respectively. Their positive gains inside a class do not imply positive gains in the full packing. These totals price the literal candidates, not an upper bound for all contracted modules.

I tested substantially more than independent rotations of fixed templates. The fitted variants include signed choices, unequal radii, 30 and 34 rows per site, four-class seams, sparse tangent polishing, and moving 16D centre directions with accumulated exterior guards. Additional full-ambient trials moved literal neighbouring rows around two-fibre insertion targets. The exact harvest assigns 4,600 rounded directions from selected near and feasible fits to 4,600 distinct incompatible incumbent points, which excludes a gain from their entire finite union even if mutual clashes among those directions are ignored.

## Exact quotient and paid peripheral searches

At the original projection radii, the projection product maximum between two distinct classes is exactly 16 or 32. Thus a repeated class state can be checked against another class using only their residuals and this scalar. I used whole original 16-point states, 20-point squares, 22-point directed triangles, 22-point square-plus-axis configurations, and three independent body-axis splits. The latter two include square-root coordinates that do not occur in the native integral midpoint palette. All template norms and internal dots were checked exactly before any search. The 27,729-state ejection search recovered one additional square class in the clean quotient. Replaying all low-price schedules against the actual stock restored the peripheral bill. The 96 nontrivial cheap splices were variants of the same additional class, and the best literal count without redesigning the peripheral stock was **209,948**.

I then removed that whole-class constraint. At class 47 each of the 32 projections could select different signed rows, independently. The pointwise banks also allow actual peripheral midpoint and head replacement and restoration of unblocked Leech roots. The larger bank has 77,868 literal variables. In one filtered 30,540-variable bank the solver returned an exact tie after changing 96 head rows. [Compressed 210,108-point exchange](data/alternate_heads96.npz). The independent field verifier checked 20,165,712 changed pairs. The compiled all-pairs replay checked all **22,072,580,778** pairs. The global search did not close its objective bound. Batch windows and re-pricing 101,247 earlier donor directions against the alternate head geometry gave no strict gain in the tested solves. `UNKNOWN` entries in [results.json](results.json) are unresolved, not exclusions.

Two additional geometric checks delimit reuse of very simple states.

- In a pure three-axis split, one original body axis `u` of squared norm 64 is replaced by the four residuals `(±u ± 8e)/sqrt(2)` for one of three common tail axes `e`. The exact quotient graph says that any two assignments using the same tail axis have body-axis product of magnitude at most 16. In dimension eight the squared coherence is therefore at most `1/16`. The Gram trace inequality `N²/8 <= N+N(N-1)/16` bounds the assignments per tail axis by 15. Each assignment buys 64 points, so this three-common-axis construction, even starting from the full Leech count and poles, is capped at **199,452**. This does not cover the square-plus-axis hybrid, off-axis tails, or site-dependent orientations.
- For exactly four axial blockers, the missing native tail direction has body `w = (h1+h2+h3+h4)/2`, where the four blocker bodies have squared norm 64 and mutually zero product. This makes a five-for-four local cap possible by lowering the four axial radii and tilting their bodies away from `w`. It is not a feasible splice. Screening the 1,856 source instances at four exact-coordinate formulas gave large exterior bills, with a minimum estimated 1,260 extra clashes. This numerical screen is not an exclusion of other axial shapes.

## Reproduce the exact results

Run here with NumPy and the CPU affinity in [AGENTS.md](../../AGENTS.md). Use a new scratch directory `RUN`. OR-Tools is only needed for the search, not for the certificates.

```sh
export OPENBLAS_NUM_THREADS=6 OMP_NUM_THREADS=8
python -B prepare.py "$RUN/source.npz"
g++ -O3 -march=native -std=c++17 -fopenmp verify.cpp -o "$RUN/verify"
for name in one_class_1024 two_classes_1536 two_classes_1792 four_classes_2816; do
  python -B export.py "$RUN/source.npz" "data/$name.npz" "$RUN/$name.npz" "$RUN/$name.bin"
  "$RUN/verify" "$RUN/$name.bin"
done
python -B verify_field.py data/alternate_heads96.npz
python -B axial_split.py "$RUN/source.npz" "$RUN/axis_graph.npz"
```

`refit.py`, `drift.py`, and `tangent.py` are experimental, and their worst dots are not exclusion bounds. `menus.py`, `paid.py`, and `shrink_paid.py` construct the finite search banks. `menus_encode.py` and `menus_search.cpp` implement the exact quotient and heuristic state search. `sat_paid.py` and `windows_paid.py` solve the pointwise conflict banks. `price.py` checks each matching edge exactly before accepting a certificate, even though its fast pricing screen uses floating point with a conservative equality band.
