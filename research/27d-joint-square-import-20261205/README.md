# Joint import of contact squares in 27 dimensions

The best new packing here has **210,108 points**, matching the [pinned Takhanov certificate](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). The [first witness](data/imported_210108.npz) imports four whole squares from 30D, abandons four old squares, and rephases another 20. It replaces 208 points, including the 16 restored Leech roots. It has 800 fewer contacting pairs than Takhanov’s witness. The [pointwise witness](data/pointwise_210108.npz) replaces 184 individual signs relative to the first witness, while retaining the same midpoint bodies. It has 672 fewer contacts than Takhanov’s witness. An independent signed-integer replay checked all 22,072,580,778 pairs in each witness.

## The paired square solve

I combined the incumbent squares with squares extracted from the archived [30D](../../verifications/improved/dim30-row-midpoint-packing/) and [29D](../../verifications/improved/dim29-takhanov-auxiliary-exchange/) stocks. The union contains 14,831 distinct squares. Of the 10,885 contributed by 30D, 10,881 still have a common 16D Barnes–Wall projection within each square. All 698 added by 29D have that same structural property. The larger inventory changed the pairings far more than it changed the carrier.

Each square offers 48 states using the six native diagonal tail lines and the three coordinate axes. A state can alternate two perpendicular lines, or keep one pair of opposite tails on a common line and use different perpendiculars at the other two slots. The 32 old octagons are fixed. The 300 auxiliary points can be discarded individually. Root overlap is disallowed between intact squares in this model. A selected square earns four points above the full Leech shell and each discarded auxiliary costs one.

In this inventory, all 59,324 contact edges are distinct, so the owner restriction on intact squares follows from geometry. At a shared owner `r`, two paired lifts with other endpoints `s_i,s_j` require `s_i·s_j + 4|t_i·t_j| <= 0`. If `s_i·s_j = -64`, the equality case of orthogonal projection off `r` gives `s_i+s_j=r`. A third partner would have nonpositive dot product with both, contradicting its dot product 64 with `r`. With at least three partners, the Leech dot alphabet therefore gives `s_i·s_j >= -32`. The corresponding unit tail lines have absolute pair products at most `1/4`. Four such lines in three dimensions would have squared Gram trace at most `4+12/16`, whereas rank and trace give a lower bound `16/3`. Thus two intact squares can share an owner only if they also share an edge. Partial signs and changing the body radii can escape this argument.

The solver allowed all 528 nonincumbent states that conflict with at most 18 incumbent squares, including all eligible old rephasings. The maximum packing size in that finite model is **210,108**. The wider heuristic searches offered states without the price cap, and separately began from each of 120 folds of the original 30D tail labels. Across those direct folds, 4,048 to 5,276 squares were individually compatible with the fixed octagons. The best ensuing greedy and rephasing run kept 1,826 squares and 236 auxiliaries, for a total of 204,356 in the finite compatibility model.

## Releasing the square and tail constraints

- **Independent signs.** Over all square bodies in the union, offer each sign of the six diagonal and three algebraic axial tails individually. Price each choice against the imported witness, allowing arbitrary simultaneous deletions of the touched original layers. A new retained-root deletion is charged only once, and an absent root can be restored whenever all its old and new lifts are gone. The solver proved infeasibility of a strict gain from all **5,376** fresh rows with at most eight off-equator blockers. The banks of **8,336** and **9,344** rows at prices twelve and sixteen remain open for strict improvement. The sixteen-blocker bank yielded the checked 184-for-184 exchange.
- **Real angles.** I tried installing an additional imported square while keeping all old squares and allowing the tails on up to 96 nearby old squares, plus direct blockers, to move in all three directions. Geometric conflicts and shared owners screened out 168 of 288 proposed fits. The 120 remaining numerical fits did not reach the 0.5 limit. The best observed worst normalized pair product was approximately **0.593797** in that search.
- **Shared contact edge.** I built new squares around 128 edges of the imported packing. For old contact roots `r,s`, take `d=s-r`. An equatorial root `u` with `u·r=0` and `u·d=64` completes the new cyclic root list `r,s,u,u-d`. The final root exists in the Leech shell, and both new owners were required to be initially retained. Reusing the existing pair over the shared edge and adding six new midpoint points would earn four points before other losses. Among 75,459 tested completions with the exact diagonal and axial palette, the cheapest in this deck still forced **66** off-equator deletions.

The strong square-screen upper counts restrict how many disjoint bodies can be used. The present experiments show how much geometry still has to be solved after that screen. Nearly all imported squares inherit the same carrier, and whole-square exchanges that clear many old bodies at once are considerably more constrained than the screen’s independent per-square counts suggest.

## Reproduction

The archived witnesses store squared-norm-128 coordinates as `a + b sqrt(2)` for off-equator rows, the omitted Leech indices, and the owners of the midpoint rows. Both archived witnesses have `b=0`. From the repository root, use the [independent midpoint verifier](../26-27-network-fold-20261204/verify.py).

```sh
taskset -c 0-7 env OPENBLAS_NUM_THREADS=7 OMP_NUM_THREADS=1 \
  python research/26-27-network-fold-20261204/verify.py \
  research/27d-joint-square-import-20261205/data/*_210108.npz
```

To reconstruct the finite search, set `RUN` to an empty scratch directory, work in this directory, and use NumPy, SciPy, Numba, and OR-Tools in the appropriate local environments. Keep assertions enabled and apply the CPU policy in [AGENTS.md](../../AGENTS.md).

```sh
python prepare.py "$RUN" --donors 30 29
python menus.py "$RUN" split
python windows.py "$RUN" split
python encode.py "$RUN/split-windows.npz" "$RUN/bank18.json"
python solve.py "$RUN/bank18.json" "$RUN/whole.json"
python export.py "$RUN" split "$RUN/whole.json" "$RUN/imported.npz"
python signed_pool.py "$RUN" data/imported_210108.npz "$RUN/signed.npz" --cost 24
python signed_encode.py "$RUN/signed.npz" "$RUN/strict8.json" --cost 8
python signed_solve.py "$RUN/strict8.json" "$RUN/strict8.result" --strict --seconds 120
```

The signed 16-blocker run changes the encode cap to 16. The exact replay of either archived witness is independent of the solver’s choice among equal solutions. The broader search `search.cpp` uses OpenMP and C++20. Use `folds.py` to generate the optional binary warm starts. `angular.py` and `hinged.py` reproduce the continuous and shared-edge tests.
