# Contact completion and antipodal recombination in 26–31D

4 December 2026. **The repository bounds improved in 29D, 30D, and 31D.** The [full witnesses and verification receipts](../../verifications/improved/dim29-31-antipodal-recombination/) give 232,272, 248,508 and 251,536. The 26D, 27D and 28D comparison counts were not exceeded.

| Dimension | Verified starting count | Best verified count | Gain |
| --- | ---: | ---: | ---: |
| 26 | 201,212 | 201,212 | 0 |
| 27 | 210,108 | 210,108 | 0 |
| 28 | 223,528 | 223,528 | 0 |
| 29 | 232,248 | 232,272 | 24 |
| 30 | 248,506 | 248,508 | 2 |
| 31 | 251,524 | 251,536 | 12 |

## What worked

The checkout and read-only GitHub origin both resolved to `743eb6f55861ca3e473e6be0d8f8491bd1ee1ab9`. In particular, the 29D working parent was reconstructed from Takhanov's hash-pinned v0.2 input and four checked exchanges, not the older 232,154-point stock used in the previous fold. The 31D seed was the full 251,524-point joint exchange, not the 251,420-point annealed module.

Matching a configuration against its negative was the strongest operation. It raised 29D from 232,248 to 232,264 immediately. Then a neutral tail-chart exchange enabled four more points from antipodal completion, and one more signed-tail union added four. In 30D the simpler direct opposite-code exchange inserts 16 points and removes 14. In 31D, count-preserving moves preceded the first positive signed-tail union, and antipodal completion took the count to 251,530. Exact selection of individual signs on a larger catalogue, with the paired exterior fixed, then reached 251,536. The selected 31D catalogue had 2,597 admitted lines and 137 conflict components, all resolved in the finite model.

The new feature was to **use a zero-gain move as a search move**. The previous 30D reflected unions and 29D two-code matching give the underlying machinery. This search selects small alternating closures even when both endpoint codes have equal size, then recomputes which missing antipodes and alternative signs are available. Four-tail reflections and octad stabilizers test further exact orthogonal charts. They are separate search arms, not necessary for the proof of the three gains.

## What did not beat the comparison

- **Actual joint 26D and 27D guard changes.** The mixed model can insert rational rows, change integer or algebraic midpoint phases, and restore an omitted Leech point in the *same* move. There is one deletion variable per actual incumbent point, and new donor pairs must also be compatible. Before the final mixed scans, the alternating cores had 128,865 26D and 46,359 27D donors. The 45-removal scans evaluated 60,000 neighborhoods per dimension. The exact clique phase was reached in 24,444 and 12,326 windows, respectively. In 26D the large-window cutoff skipped 24,669 more. There was no verified gain. The subsequent cross-plane imports changed Leech and tail coordinates simultaneously. They yielded 47 viable 26D rows, including 17 with a single blocker, and 12 viable 27D rows. The targeted mixed windows seeded with those imports also found no gain. These are bounded searches, not upper bounds on either full bank.
- **Releasing paired guards.** With the paired exterior otherwise fixed, I opened one or two antipodal lines at a time, kept all original unpaired rows eligible, and rebuilt both signs over the admissible directions. There was no strict gain over the starting code in 120 selected 26D windows (59 unresolved), 61 selected 27D windows (all solved), and 128 selected 28D windows (all solved). All 128 analogous 30D windows had at least one unresolved component under the time cap.
- **New body coordinates and nonnative phases.** Let (z,u,v) be stock rows with (z\cdot u=64) and (u\cdot v=z\cdot v-64). Then (u+v-z) has squared norm 128. This produces contact corners spanning equatorial, midpoint and auxiliary layers, not just another colour over a known midpoint. I sampled more than 200,000 distinct new corners each in 26D, 28D, 29D, 30D and 31D, and 181,242 in 27D, before adding equatorial refunds. I also tested quarter-contact averages with squared tail norm 48, orthogonal averages with squared tail norm 64, and new rational and quadratic phases on old carriers. The combined 28D core had 9,489 donors. A 140,000-window scan yielded 35,937 exact clique tests without a branch cap or a gain. The 29D combined bank gave a small three-for-two trade against 232,248, but its exact union with the 232,272 witness did not increase the count.
- **Larger-to-smaller sections.** I enumerated all coordinate or signed-sum-zero block cuts in the chosen tail class and restored every equatorial Leech root no section point blocks. For 28D, the best sections of the tested 29D, 30D and 31D witnesses gave 213,426, 217,129 and 215,524. These cuts do not compete with the dedicated 28D construction. The result is not a bound for arbitrary projections or perturbed sections.

## Reproduction

`recombine.py` implements the signed-permutation matching and neutral moves. `antipodal_walk.py` alternates them with exact matching against the current negative. `free_signs.py` and `leased_signs.py` use OR-Tools for the finite signed subproblems. `stabilizer.py`, `triality_walk.py`, and `splice_planes.py` provide the wider chart and cross-plane tests. `corners.py`, `averages.py`, and `rephase.py` create priced donor files. `merge.py`, `coalition.cpp`, and `compound_windows.cpp` run compound exchanges over those files. `sections.py` scans the signed-block cuts. `common.py` normalizes coordinates and authenticates the sources.

Use the existing [CPU affinity policy](../../AGENTS.md). NumPy and SciPy suffice for the matching searches. The 26D and 29D external inputs are given by `--cert26` and `--cert29` respectively. The former takes the pinned 26D v0.2 archive. The latter takes the **232,248** reconstruction from the [29D three-colour replay](../../verifications/improved/dim29-three-colour-restore/#exact-replay), whose canonical hash is checked by the loader. The higher integral witnesses verify without any upstream download using the [release verifier](../../verifications/improved/dim29-31-antipodal-recombination/verify.py).

The frozen proof data are sufficient for verification even if a solver chooses different neutral moves or tied optima on replay. See [results.json](results.json) for the numerical search scopes.
