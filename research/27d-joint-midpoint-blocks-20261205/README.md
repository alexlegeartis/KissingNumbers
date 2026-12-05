# Re-pairing the 27D midpoint layer in signed blocks

5 December 2026. **No new lower bound.** The benchmark remains [Takhanov's 210,108-point 27D construction](https://github.com/k-nic/KissingNumbers). Instead of adding tails to fixed bodies, this experiment changes the actual Leech contact edges used to make midpoint bodies, and assigns the two signs independently.

## Exact 128-for-128 reconstruction

Two searches returned distinct 16-for-16 exchanges. Each exchanged 16 signed lifts and changed which Leech roots shared their midpoint bodies. The old and replacement signed incidences both give degree four at every omitted Leech root. The two switches needed no exchange of axial heads, poles or equatorial roots.

Take translations on the 16-coordinate complement, shortened Golay sign changes, central body inversion, and signed permutations of the three tail coordinates. The transport scan considers 98,304 labelled images of the two seeds. Eight different nontrivial blocks survive the exact checks. The eight blocks have disjoint removal sets, disjoint addition sets, and no new cross-block conflicts. Any subset gives a valid code, so these blocks give **256 distinct embedded configurations** of size 210,108. This is not a claim about their isometry classes.

Using all eight changes **128 signed lifts over 64 old versus 64 new midpoint bodies**. The calculated contact-count changes among retained rows are nonzero at 34,880 points, even though the total contact count is unchanged at 424,420,110. The independent [verifier](verify.py) checked all **22,072,580,778** pairs in the combined code against dot limit 64, with squared norms 128. The [compressed exchange](data/rewired_128.npz) contains literal removal and addition rows and the actual new endpoint indices. Neither the solver nor the discovery bank is required to verify it. The two original [seed A](data/seed_a.npz) and [seed B](data/seed_b.npz) exchanges are also included.

## The incidence threshold for a gain

Fix the 300 original heads and poles. Allow any subset of the entire **2,966,566** contact chords between the **13,248** original deleted roots, change every pairing, and choose signs independently from the 12 native tails `permutations(±4,±4,0)`. Unused roots can all be restored. Nothing requires whole Golay orbits, old cycles, or antipodal pairs to survive.

For two lifts sharing an endpoint `r`, let `s,u` be their other endpoints and `t,v` their tails. Their bodies are `(r+s)/2` and `(r+u)/2`. The dot inequality becomes `s·u + 4 t·v <= 0`. Writing the two partners as `r/2` plus vectors perpendicular to `r` gives `s·u >= -64` with equality only if `s+u=r`. Thus a signed tail cannot repeat at an owner. Two distinct tails at positive dot 16 require complementary partners whose sum is `r`. A tail cannot have two positive-dot neighbours because they would both need the identical partner, yet neither could be opposite to the other. The positive-dot graph on the selected tails must be a matching. An exact enumeration of the 12-tail alphabet leaves **36 possible sets of size five and none of size six or more**. Every size-five set contains two positive-dot edges.

For any selection, let `d(r)` count its signed lifts incident to root `r`, and `U` be the used roots. After restoring unused roots the total is `196,860 + sum_{r in U}(d(r)/2 - 1)`. It cannot exceed 210,108 if every root has degree at most four. The complete head-compatible scan has **586,918 eligible bodies and 4,465,608 signed lifts**. Exactly **648** roots can even support a five-lift junction locally. This gives a **210,432 ceiling** for the whole fixed-owner, fixed-auxiliary, native-tail family, ignoring conflicts outside each junction. The 210,432 ceiling is not asserted attainable.

The candidate's price is the number of literal incumbent midpoint rows it conflicts with. For an incumbent row the raw scan counts its copy as a clash. Its antagonist decision is handled separately, and this convention does not affect a threshold above one. **No five-lift junction exists if each row's price is at most 39.** At price 40, 128 roots pass the local test. In particular any strict improvement with the native palette, the fixed heads, and only the old deleted roots must use a replacement row that individually conflicts with **at least 40** incumbent midpoint points. This is a finite obstruction to the entire cheap bank, not a local solver timeout. It does not apply to arbitrary real tails, off-chord bodies, moving heads or paying new equatorial roots.

A separate check allows **paired** lifts on the six native lines and the three algebraic axes `4 sqrt(2) e_i`. For three possible partner roots `s1,s2,s3`, projecting their sum onto the common owner gives squared norm at least 288. Because each partner has squared norm 128, the sum of their three pair products must be at least −48. Each product must be nonpositive, and distinct Leech root products are multiples of 32 here. Thus any allowed tail product has magnitude at most 8, and in this nine-line palette all three tail lines must be orthogonal. There are four line triples to test. No trivalent owner survives the complete fixed-head scan, so the entire paired nine-line family is also capped at 210,108. Paying just **two** axial head points, with the same signed body at opposite axial tails, can open **728** locally compatible trivalent owners for one such payment. This is an existence count for individual junctions, not for simultaneous junctions or a gain. For two of the best payments the cheapest seeded algebraic axis lift still conflicts with 106 rows of the rewired midpoint stock. Joint algebraic refills for those payments produced no strict gain in the tested windows.

## Searches outside that obstruction

- The rational palette rotates native tails in each coordinate plane by three exact Pythagorean angles and independently selects both signs. There are 142,144 literal options in the fixed-owner bank with price at most 38, including the incumbent. An independent exact local-clique scan finds that no owner supports five, proving that no selection in this entire rational bank beats 210,108. Separate block searches also admitted explicitly seeded five-junctions above that price cap. Those windows did not yield a strict gain.
- The 64 changed owners expose **288,256** contact edges to still-retained roots. These were priced around the 128-for-128 code, with the original 300 auxiliary points kept. The exact window searches allow that paid exterior root to be shared by multiple lifts, so they do not charge it once per lift. Exactly 16,384 priced signs on 224 still-retained roots entered the combined bank at midpoint clash cost at most 25. No strict gain occurred in the completed windows. An enlarged chart uses all 648 potential native five-junction owners and prices 2,831,250 contact edges to still-retained roots. Its 77,872 signed lifts pricing at most 18 were searched with at least three new lifts required at the paid pivot owner.
- New bodies were also formed as centroids of whole contact triangles and tetrahedra touching the 64 switched-owner chart. Their tail numerators come from regular simplices of the required radii. All 4,736 triangles and 7,360 tetrahedra of the specified chart were priced. These are off-chord candidate bodies with three or four independently charged owners. The coarse price cap leaves 1,024 signed triangle lifts and no tetrahedral lifts. The resulting exact window solves found no improvement. In the 159,552-row low-price union with this exterior bank and the triangle lifts, each old owner can still support at most four, while 208 newly paid owners can support up to four and 16 can support up to five. All paid lifts touch one of the 64 switched owners, so there can be at most 256 of them. Even giving every old owner full credit and ignoring cross-owner conflicts, those 256 lifts can add at most 68 net points under the computed capacities. This caps that finite union at 210,176, without closing the gap to a tie.
- In an ambient search initialized by the rewired geometry, pairs of new lifts can pay one new equatorial root, and a single lift can instead use two already deleted roots. The optimizer moves the new bodies, the tails and the actual blocking rows in all 27 coordinates, including old signs independently. The best saved worst dot was 0.53048084 on the unit sphere, above the required 0.5. This run was stopped with 25 saved best iterates. Rounding the sufficiently moved rows and proposed insertions produced 2,589 integer ray directions. An exact matching assigns each of these directions a distinct incompatible incumbent row, excluding an increase from any mixture of those particular rounded directions, even without checking conflicts among them. This is not a continuous exclusion.

[results.json](results.json) separates exact claims from window and numerical outcomes. In particular the interval between 210,108 and the scoped ceiling is open, and no upper bound for the unrestricted packing problem is inferred.

## Replay

From this directory use NumPy, SciPy and Numba. OR-Tools is only needed for the search windows. Set `RUN` to an existing scratch directory. Use assertions and pin CPU workers per [AGENTS.md](../../AGENTS.md).

```sh
export OPENBLAS_NUM_THREADS=6 OMP_NUM_THREADS=1
python -B verify.py data/rewired_128.npz --full --export "$RUN/coordinates27.npz"
python -B source_phase.py "$RUN/phases.npz"
python -B stock.py "$RUN/phases.npz" "$RUN/stock.npz"
python -B head_bank.py "$RUN/phases.npz" "$RUN/stock.npz" "$RUN/head.npz"
python -B stars.py "$RUN/phases.npz" "$RUN/stock.npz" "$RUN/head.npz" "$RUN/stars.npz"
python -B paired_axes.py "$RUN/phases.npz" "$RUN/stock.npz" "$RUN/axes.npz"
python -B paired_axes.py "$RUN/phases.npz" "$RUN/stock.npz" "$RUN/head_coupons.npz" --one-head
python -B price.py "$RUN/phases.npz" "$RUN/stock.npz" "$RUN/prices.npz" --ceiling 96
for k in 39 40 44; do
  python -B stars.py "$RUN/phases.npz" "$RUN/stock.npz" "$RUN/prices.npz" "$RUN/stars$k.npz" --ceiling "$k"
done
python -B price.py "$RUN/phases.npz" "$RUN/stock.npz" "$RUN/expanded.npz" --expanded --ceiling 38
python -B windows_bank.py "$RUN/phases.npz" "$RUN/stock.npz" "$RUN/stars44.npz" "$RUN/expanded.npz" "$RUN/bank44.npz" --ceiling 38 --stars-per-root 4
python -B incidence.py "$RUN/bank44.npz" "$RUN/expanded_local_degree.npz" --max-test 8
python -B transport.py "$RUN/phases.npz" "$RUN/bank44.npz" "$RUN/modules.npz" data/seed_a.npz data/seed_b.npz
python -B compose.py "$RUN/modules.npz" "$RUN/rewired.npz"
python -B verify.py "$RUN/rewired.npz"
```

The extended `outside.py` and `simplex.py` searches read the output of this replay. `rebase.py --literal` updates the signed point bank using the archived 128-for-128 switch. The exploratory solver models accept separate boolean decisions for the old stock, new lifts, restored roots and newly paid roots. `relax.py` reads the existing ambient optimizer in the tracked [shell transplant study](../26-27-shell-transplants-20261205/).
