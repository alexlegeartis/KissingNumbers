# Ambient guard motion and multi-frame transplants in 26D and 27D

5 December 2026. **26D reaches 201,214, up two; no new 27D bound.** The 26D [coordinate package and exact verifier](../../verifications/improved/dim26-ambient-guard-rebuild/) contains the final witness, both 201,213-point precursors, and a full replay. The 27D target is still strictly above [Takhanov's 210,108](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1).

## What broke the 26D barrier

Previous central-section searches held the projected inequalities fixed. In this experiment a violated inequality identified a literal exterior guard to move. The optimizer adjusted the guard in all 26 coordinates, together with the old axes, tetrads, and 105 candidate chamber rays. We repeatedly scanned the complete current exterior for new violations, expanded the set of movable rows, and kept promising iterates. Most nominally released guards hardly moved. We snapped those back to their exact original coordinates, then used a tangent-space linear program to increase the least angular margin of the remaining changed points. Two starting layouts gave strict margins and exact 201,213-point witnesses. The actual moved outside points were Leech roots, not midpoint rows.

Tail reversal preserves the old integral stock. A joint compatibility search used the two 201,213-point constructions, their tail reversals, and the original rational rows or their reversals. It found a larger induced code. Restoring selected original rows to the unchanged bank leaves a **111-for-113** certificate, with **34 exterior Leech roots and 77 rational rows** replaced. Neither the local linearization nor a numerical tolerance is part of the proof. Only the resulting integer ray directions enter the final exact comparison. Enlarging the exact union to all 16 found integral-stock stabilizers gave no three-point gain in the completed instance.

## Distinct experiments in 27D

- **Move actual exterior guards.** Free the complete 476-point central section, split an old point along a weak tangent direction, or initialize with near-feasible section imports. Separately, open the neighbors of an omitted Leech root or start from an approximate hole identified by full-stock searches. None of the tested iterates gave a verified improvement. The closest freely searched single-point holes had unit dot about 0.53452, with hundreds of actual blockers.
- **Change the axial code itself.** Replace one 48-point cap by 49 points. In an orthonormal body frame, project 24 axes and a new axis into a regular simplex of size 25, use both signs of the original 24 vertices and one sign of the extra vertex, and lower the common squared tail latitude from (1/2) to (11/23). The 49 rows are mutually legal before checking the exterior. The tested frames and signs crowded thousands of existing points. Joint continuous repairs did not give a new witness.
- **Transplant whole frames.** Generate arbitrary Golay sextet actions, products, Mathieu permutations that do not fix the reference octad, and tail permutations. Check each declared Leech-shell isometry on the full shell. Compute the exact maximum compatible union of two witnesses by matching their conflicting exclusive rows. In a separate multi-source test, mix the cheap donors from many frames, and use blocker matching to reduce the possible positive trades. The 128 initial and 200 wider two-copy tests gave no gain. The wider combined menu has 93,990 distinct donors. Of 480 sampled release windows, 304 were infeasible, 80 were screened out without a solve, and 96 were time-limited. The full wide union is unresolved.
- **Rebuild the dense odd shell with arbitrary tail characters.** Beyond coordinate characters, allow each new tail coordinate to carry an arbitrary linear character of the 12-bit Golay group. Optimize real amplitudes and a variable shared amplitude on unmarked coordinates. These runs targeted gains of 8,192 in 26D and 16,384 in 27D over the intact Leech shell, without relying on Takhanov's midpoint layout. None was close enough for an exact certificate. There is no upper bound from these optimization runs.

The important asymmetry is especially simple to reproduce. In the 26D pin, **64 omitted roots have no integer off-equator blocker**, although the old rational chamber points block them. In 27D all **13,248 omitted roots** hit **four source midpoint points each at unit dot (3/4)**. Restoring the exact omitted root would require each of its four blockers to move by at least 18.59 degrees on the unit sphere. In particular switching on an infinitesimal tail on one of those Leech directions cannot restore it. This observation is for the pinned coordinates, not an obstruction to new midpoint layouts.

## Replay

The final record does not depend on any optimizer or earlier search archive. From the repository root, replay it with:

```sh
taskset -c 0-15 env OPENBLAS_NUM_THREADS=8 python \
  verifications/improved/dim26-ambient-guard-rebuild/verify.py --full
```

For discovery replays use NumPy, SciPy, Numba, and OR-Tools where the scripts require them. Set `RUN` to a new scratch directory, pin CPU workers per [AGENTS.md](../../AGENTS.md), and run the following from this research directory. The old 105-ray starting layouts used for the two verified 26D precursors are included in [data](data/). The search and polishing iterates can vary with BLAS and solver builds.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B prepare.py "$RUN"
python -B root_prices.py "$RUN/init26.npz" "$RUN/root26.npz"
python -B root_prices.py "$RUN/init27.npz" "$RUN/root27.npz"
python -B ambient.py 26 "$RUN/init26.npz" "$RUN/near26.npz" --seed 3 --expand 26 --rounds 13
python -B polish.py "$RUN/init26.npz" "$RUN/near26.npz" "$RUN/polish26.npz" --snap .001
python -B stabilizer26.py "$RUN/init26.npz" "$RUN/stabilizer26.npz"
```

The finite donor tests used `prepare.py --donors` with the preceding local head-retiling and network-fold archives. Those optional catalogues are not included here. The exact record, the omitted-root audit, and the 26D precursor starting data do not need them. [results.json](results.json) reports completed finite scans separately from time-limited optimizations.
