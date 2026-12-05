# Moving the light frames in 27 dimensions

**Best new packing in this campaign, 199,462 points.** The 27D comparison remains [Takhanov’s 210,108-point coordinate certificate](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). The three-octad assembly grew from 199,244 to 199,462. That gain came from combining grids, trading individual signed lifts, and restoring Leech roots. The mobile-projection experiment gives a separate exactly checked gain in a local interface.

## Moving the centres and residuals

In one heavy octad chart write each resident of site i as `(a_i, rho_i r)` in the 16 light and 11 residual coordinates. The centre and radius satisfy `||a_i||²+rho_i²=1`, and each `r` is a unit vector. For fixed residual codebooks, the maximum product between two sites is exactly `a_i·a_j + rho_i rho_j max(r·s)`. Likewise, a fixed guard `(p,q)` constrains a site by `a_i·p + rho_i max(r·q) <= 1/2`. This lets the fit handle complete grids with 17 centre parameters per site before freeing the literal residuals and then individual rays.

Two distinct guard constraints can prohibit a scalar contraction entirely. If two retained Leech roots have opposite light projections and the same residual direction as one resident, their two dot inequalities imply `rho_i <= 1/sqrt(2)`. The internal residual code has a distinct orthogonal pair and requires the reverse inequality. The new centre must be orthogonal to the light projections of all such guard pairs. The integer rank scan on grids 0 and 7 locks the radius of every active site in the sampled patches of 16, 32, 64, and 128 sites per grid. At 16 sites it also pins five centre directions up to sign. Those guards are gone when both complete grids are released.

Even with both grids released, the fixed residual templates create a geometric cost. There are eleven cross-grid site pairs with an identical residual direction and a 60-degree angle between the original light centres. Compatibility forces the new light centres to have nonpositive dot product. A verified matching of size ten among those pairs proves that at least ten different sites must move their light direction by at least 15 degrees if both radius constraints are kept.

Numerical refits that also released the residuals and individual rays reduced the worst product to about 0.500052 in a 48-site patch. Paying 22 rows reduced the best observed value to about 0.500008. Those iterates are still above the kissing limit. Screening rounded directions and restoring original alternatives gave a [verified 196,757-point code](data/mobile_196757.npz), on the same 195,804-point fixed exterior for which the exact original-coordinate control gives 196,736. The solver selected 953 rays, including 907 mobile directions. The original-coordinate optimum retains 932. This is a 21-point gain within the two specified banks on that exterior. The independent all-pairs replay checked **19,356,560,146** pairs of the mobile witness. Releasing small parts of the boundary of the complete first grid had less room to move.

The [197,614-point boundary witness](data/boundary_197614.npz) preserves the entire fixed exterior of one such test. Its finite bank fits eleven new mobile rays. Their light projections move a median distance of 0.0371 from those of the nearest original unit rows. The exact original-coordinate control also reaches 197,614 in that bank. I therefore credit the new geometry as a feasible rearrangement, with no count gain attributable to mobility in this comparison. The normalized-ray verifier independently checked all 19,525,547,691 pairs.

## Recombining and exchanging actual points

- Form the 45 compatible grid blocks independently, and take exact maximum two-source unions using the bipartite conflict graph. Allow signed tail permutations for each grid. The widest run reached 199,452 in the finite matching model. Intermediate coordinate sets provide different starting points for signed exchanges.
- Price signed lifts over 46,080 grid bodies against the actual retained points, with the old radical rows included. The 24,610 candidates in the pooled five-blocker bank can share a paid root. Restored Leech roots also count individually. The time-limited exact-integer solver returned gain 73, with an open upper bound. An independent ejection search using complete square bundles found gain 78 and reached an exactly checked 199,457. Repricing alternate body pairs at sites with already-paid roots added another four, yielding [199,461 points](data/assembly_199461.npz). The independent quadratic verifier checked all 19,892,245,530 unordered pairs.
- The exact union of that assembly and the mobile patch has 199,462 points. Its two incoming rays are original Leech roots. Taking the maximum union of the 199,461-point assembly with the whole Leech shell gives the same count by restoring two roots and removing one off-equator point. An independent replay checked all **19,892,444,991** pairs of the [compact 199,462-point witness](data/assembly_199462.npz).
- Against Takhanov, replay the same 46,080 grid bodies and retain every fresh signed lift at total individual price at most five. The resulting 384-point bank has exact maximum gain zero, allowing all simultaneous original deletions and root restorations. Augmenting it with alternative squares at 2,752 sites with already-paid roots gives 184,304 distinct bodies and 1,928 signed lifts at price at most seven. That entire second finite model also has exact maximum gain zero. It admits a 72-for-72 off-equator exchange with 24 root payments and 24 restorations.

These finite models do not settle larger prices, different body radii, or changing the complementary guard geometry. The projection bounds above assume the listed residual directions are kept.

## Replay

The archived witnesses replay independently of the numerical solvers. Follow the [CPU affinity policy](../../AGENTS.md). With `RUN` set to a scratch directory, generate the stock with `python ../27d-three-octad-gluing-20261205/prepare.py "$RUN/stock.npz"`.

```sh
g++ -O3 -march=native -std=c++20 -fopenmp verify_field.cpp -o "$RUN/verify-field"
python field_input.py "$RUN/stock.npz" data/assembly_199462.npz "$RUN/assembly.bin"
"$RUN/verify-field" "$RUN/assembly.bin"
python replay_rays.py "$RUN/stock.npz" data/boundary_197614.npz "$RUN/boundary.bin"
g++ -O3 -march=native -std=c++20 -fopenmp ../27d-contracted-seams-20261205/verify.cpp -o "$RUN/verify-rays"
"$RUN/verify-rays" "$RUN/boundary.bin"
python replay_rays.py "$RUN/stock.npz" data/mobile_196757.npz "$RUN/mobile.bin"
"$RUN/verify-rays" "$RUN/mobile.bin"
```

The exploration uses NumPy, SciPy, Numba, and OR-Tools. `prepare.py` reads the previously generated grid assignments from the three-octad workspace. Use `locks.py` for the exact guard ranks and matched interfaces. `fit_grid.py`, `refill.py`, and `ambient_grid.py` fit increasingly free configurations. The other scripts price and retain literal coordinates. [Results](results.json) give the recorded controls and exact counts.
