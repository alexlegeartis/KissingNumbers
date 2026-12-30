# Verification of repository constructions

30 December 2026 — [Eleven orthogonal lines in 45D](verifications/improved/dim45-eleven-lines/) give **7,672,868 points**. Refitting 969,003 directions adds 22 points to the nine-group construction, improving [Yingying Yu’s LoopOPT result](https://github.com/YUYING07/LoopOPT/releases/tag/kissing-45d-7672849) by **19**.

30 December 2026 — [Exchanging root products on individual E8 lines](verifications/improved/dim36-e8-line-exchange/) raises **36D to 547,720** (+304). With 157,048 specified points fixed, this attains the maximum for four doubled E8 blocks and an arbitrary real four-dimensional tail.

30 December 2026 — [Seventeen tail lines](verifications/improved/dim37-orthogonal-tails/) raise **37D to 602,192** (+836). The new frame supports 34 groups of 4,096 points. A separate [conditional bound](verifications/improved/dim37-orthogonal-tails/BOUND.md) permits simultaneous changes to 271,568 points.

30 December 2026 — [Centering the QR48 heads](verifications/improved/dim38-39-linked-qr48/) preserves **775,548 in 38D**. A double circulant raises **39D to 1,017,236** (+1,024). Each added point touches 552 dense points.

30 December 2026 — [Binary support and sign exchanges](verifications/improved/dim59-68-sign-exchanges/) raise all ten bounds in **59–68D**. The largest relative gain is **7.238% in 63D**, reaching **256,280,626**. The new 68D construction has **523,992,248** points.

30 December 2026 — [Ternary phases from Meadows codes](verifications/improved/dim86-90-ternary-phases/) improve **86–88D and 90D**. With 10,206 phases on each of 130,944 supports, **90D** reaches **22,257,594,908** after rechecking the smaller layers.

30 December 2026 — [All 72 E6 heads](verifications/improved/dim94-e6-transversal/) fit in **94D**. Four additional fibres give **4,294,967,296** more points, bringing the lower bound to **78,452,051,192**.

29 December 2026 — [Binary projections and affine sign codes](verifications/improved/dim59-68-binary-projections/) improve **59–68D**. In 59D a 23-label projection replaces the P48p lift and gives **57,519,558** points. In 62D the gain is **6,688,680**, reaching **180,421,948**. Run `python3 -B verifications/improved/dim59-68-binary-projections/verify.py` for the ten bounds. The replay checks every support intersection, sign constraint and dense projection.

29 December 2026 — [Parity checks for the signed dodecacode](verifications/improved/dim94-96-dodecacode-parity/) improve **94–96D**. An inner code of 1,052,672 points adds **4,165,632** in both 94D and 95D and **11,354,112** in 96D. Run `python3 -B verifications/improved/dim94-96-dodecacode-parity/verify.py` to check the signed inner code and all changed interfaces.

29 December 2026 — [Punctured axes and Julin sign projections](verifications/improved/dim89-93-julin-projections/) add **1,111,040** points in each of **89D and 91–93D** on the same 993 Golay patterns. Run `python3 -B verifications/improved/dim89-93-julin-projections/verify.py` for both inner codes and their compatibility checks.

> **77–85D correction, 29 December 2026.** [The original lifts](research/gamma72-distance-20261229/) contained pairs at 5/8. [Extra signed Γ72 triples](verifications/improved/dim77-84-gamma72-extra-triples/) in 77–84D and the [first correction](verifications/improved/dim77-85-gamma72-rebuilt/) in 85D now exceed all nine withdrawn figures. **85D reaches 6,300,121,943**.

29 December 2026 — [A class of 16,505 signed P48p heads](verifications/improved/dim49-59-p48-shell/) and new assignments improve all eleven bounds in 49–59D. The largest gains are **+1,864 in 58D** and **+2,503 in 59D**, giving **56,562,233** and **57,314,009** respectively.

[Current verification scope and commands](#current-verification-scope) · [Results and sources](README.md#results-and-construction-history)

12 December 2026 — [Quaternary frames](verifications/improved/dim28-31-quaternary-frames/) give **224,656 in 28D** and **251,942 in 31D**. The gains over the previous repository bounds are **1,128** and **342**. Rebuilding both witnesses from the Golay code and checking their integer and quadratic-field coordinates covers all 25,235,046,840 and 31,737,259,711 unordered pairs.

12 December 2026 — [Frame exchanges in 29D and 30D](verifications/improved/dim29-30-frame-exchanges/) give **232,515** and **249,336**, respectively. These improve Takhanov’s [dated bounds](common/cohn_20261212.json) by **123** and **36**. The complete geometry checks cover 27,031,496,355 and 31,084,095,780 unordered pairs. Independent signed integer checks cover the inserted rows at every step. Reversing the exchanges recovers both original coordinate matrices in order.

12 December 2026 — [Mixed heads in 31D](verifications/improved/dim31-mixed-heads/) give **251,600**, up 64 from the 251,536-point parent. The exchange replaces 472 rows with 536. All 31,651,154,200 unordered pairs pass the exact geometry check. A separate signed-integer calculation covers all 134,713,684 pairs involving at least one insertion.

12 December 2026 — The [35D witness](verifications/improved/dim35-dense-pair-splits/) checks **415,384** directions from Carder’s pinned archive. The [43D witness](verifications/improved/dim41-43-affine-sections/) checks **2,921,383** points by recounting 119 families and testing 3,470 individual body points and eight pure directions. The [45D witness](verifications/improved/dim45-p48m-partial-section/) checks **7,655,929** points by counting 56 full families and checking 33 tilted directions and one pole. All three exceed [Cohn’s dated entries](common/cohn_20261212.json). The external values in 25–27D are comparisons. The retained certificates in those dimensions prove the numbers in the “this work” column.

5 December 2026 — [Balanced Hamming chart restoration](verifications/improved/dim67-balanced-chart-restoration/) completes six previously partial banks and raises **67D to 454,699,272** (6,656 added, 5,376 removed; net +1,280).

5 December 2026 — [Pointwise sparse-bank refill](verifications/improved/dim67-pointwise-sparse-refill/) restores 15,104 signing patterns on eight omitted supports and raises **67D to 454,697,992**, without removing any incumbent point.

5 December 2026 — The [38D coupled octad–star continuation](verifications/improved/dim38-joint-sparse-continuation/) replays **662,556** (+4 over the retained 662,552 predecessor). It checks 262,144 dense points, 397,568 signed octad points, 272 stars and 2,572 signed roots using the pinned Carder support file.

5 December 2026 — The [35D joint three-split exchange](https://github.com/alexlegeartis/KissingNumbers/tree/f0399e5dcf6b1312f34c24b8c839ecc51d0dfe1b/verifications/improved/dim35-dense-pair-splits/) verifies **415,373** with exact integer angles against every retained dense, sparse, and rephased octad layer.

4 December 2026 — [Antipodal recombination in 29–31D](verifications/improved/dim29-31-antipodal-recombination/) verifies **232,272**, **248,508**, and **251,536** with exact integer dot products on all unordered pairs and a second signed-int64 check of all changed interactions.

4 December 2026 — The [40D joint octad–star rebuild](verifications/improved/dim40-joint-octad-star-rebuild/) proves **1,140,183**. Its self-contained NumPy verifier exactly reconstructs the QR body, reads the pinned octad supports and star banks, and checks all layer interfaces.

28 November 2026 — [Jointly rephased Hamming banks transferred to 61D](verifications/improved/dim61-joint-hamming-transfer/) give **122,604,210** contacts, up **2,279,424** (+1.8944%) from 120,324,786. The construction adds 1,113 full banks and preserves old support populations; it does not assert that all old sparse vectors are unchanged. The extension checker replays every new support overlap and its angles; it inherits the pinned heavy predecessor proof.

28 November 2026 — [Joint parity rephasing](verifications/improved/dim60-joint-parity-banks/) raises **60D to 86,423,592**, up **3,569,664** (4.308%) from 82,853,928. It preserves every old support's population, not every old vector, and adds 1,813 verified sign banks.

28 November 2026 — Sixteen [affine-translate sign banks](verifications/improved/dim60-affine-translate-banks/) add **32,768** points to the verified D4-fold configuration, with no deletions, raising **60D to 82,853,928**. The Python wrapper replays the inherited D4 geometry and the new Node verifier; the binary parent minimum remains inherited from its pinned package.

27 November 2026 — Folding eight affine-cube coordinates into four D4 head coordinates raises **60D to 82,821,160** (+13,116,536, or 18.82%), with an exact guarded sparse layer. [Exact replay](verifications/improved/dim60-d4-affine-cube-fold/).

The 60D replay needs Node.js. It reconstructs the guarded sparse support/sign families; the minimum distance of the hash-pinned 80-coset parent is checked in its own package.

27 November 2026 — Independent linear selectors in the contracted quadratic conflict graph double the 63D spike layer and raise **63D to 234,222,852** (+2,031,616), preserving all non-spike points. [Exact replay](verifications/improved/dim63-doubled-spike-quotient/).

27 November 2026 — Opposite-tail three-donor groups on paired body sites raise **65D to 424,312,658** (+135,166), retaining 30 signed atlas fibres. The four-site layer uses the same cited existence theorem. [Exact replay](verifications/improved/dim65-pair-triple-rails/).

27 November 2026 — A marked QR16 construction with all old QR15 phase banks retained raises **90D to 21,956,424,500** (+3,620 vs the previous package). Its 4,378 new rays replace the previous 758; they are not counted together. [Proof and exact replay](verifications/improved/dim90-qr16-constant-rails/).

26 November 2026 — A new weight-18 QR shell over an equal-size rephased QR15 replacement raises **90D to 21,956,420,880** (+758). The packed witness verifies every new cross-layer constraint and retains the previous-size base. [Proof and exact replay](verifications/improved/dim90-qr18-marked-pencil/).

26 November 2026 — A one-for-forty split of a central QR word gives **1,139,159 in 40D** (+39 over Smart + Edel–Rains–Sloane), retaining all signed octads and roots. [QR48 central-word split with an exact forty-daughter shell](verifications/improved/dim40-qr-central-split/).

26 November 2026 — Transferring the scaled D4 projection and rational heads from P48m to P48n gives **7,655,249 in 45D** (+36). [Proof and exact replay](verifications/improved/dim45-p48n-d4-heads/).

26 November 2026 — Replacing the P48m normal frame and adding two compatible families raises 45D to **7,655,213** (+122 from the preceding certificate). [Proof and exact replay](verifications/improved/dim45-p48m-d4-heads/).

26 November 2026 — A new scaled D4 embedding in P48m and rational heads give **7,655,091 in 45D** (+35). [Proof and exact replay](https://github.com/alexlegeartis/KissingNumbers/tree/91c1bef4ebe42f0b774adb0f29b069af2697d481/verifications/improved/dim45-p48m-d4-heads/).

23 November 2026 — Replacing the remaining pure poles by a 94-point antipodal code improves 59D to **56,969,157**. [Exact replay](verifications/improved/dim59-p48-pure94/).

23 November 2026 — Transferring signed support banks between dimensions raises **60D to 68,721,704** (+688,128) and **61D to 118,850,346** (+210,944). [Exact replay](verifications/improved/dim60-61-rm80-guard-transfer/).

23 November 2026 — Delsarte–Goethals spike banks and short guards raise **62D to 172,734,988** (+600,576) and **63D to 232,191,236** (+2,031,616). [Exact replay](verifications/improved/dim62-63-dg-spike-banks/).

23 November 2026 — Spike-amplified Delsarte–Goethals layers add **982,920** contacts in 60D and **1,474,440** in 61D, for **69,704,624** and **120,324,786** respectively. [Exact replay](verifications/improved/dim60-61-dg-spike-banks/).

**Withdrawn.** 23 November 2026 — Replacing the Barnes–Wall tail by the 1,154-point Zinoviev–Ericson code raises **85D to 6,297,176,738** (+2,055,936). [Exact replay](verifications/improved/dim85-gamma72-ze99-tail/).

23 November 2026 — Split-amplitude Delsarte–Goethals replacements raise **64D to 422,673,152** (+4,194,176) and **65D to 422,678,354** (+3,678,080). The 65D four-site count inherits its existing theorem. [Exact replay](verifications/improved/dim64-65-dg-split-amplitudes/).

**Withdrawn.** 23 November 2026 — Using complete antipodal small-dimensional tails raises **82D to 6,269,068,246** (+14,289,094) and **83D to 6,278,746,180** (+13,542,662), with the Γ72 carrier unchanged. [Exact replay](verifications/improved/dim82-83-gamma72-antipodal-tails/).

23 November 2026 — Rephasing the overlapping sparse banks and adding off-axis donors raises **66D to 434,471,332**, **67D to 454,416,648**, and **68D to 486,029,082** (+83,966, +348,160 and +638,976). [Exact replay](verifications/improved/dim66-68-dg-rephased-banks/).

**Withdrawn.** 23 November 2026 — Choosing the sign of the norm-eight component separately gives **6,269,087,562 in 82D** (+3,172) and **6,278,767,980 in 83D** (+11,040). [Exact replay](verifications/improved/dim82-83-gamma72-signed-apron/).

**Withdrawn.** 23 November 2026 — Signed norm-4+8 packets with the Zinoviev–Ericson tail raise **85D to 6,297,207,062** (+30,324). [Exact replay](verifications/improved/dim85-gamma72-signed-apron/).

**Withdrawn.** 23 November 2026 — A separate norm-four tail layer gives **6,292,644,032 in 84D** (+255,920 over its preceding public construction) and **6,297,321,110 in 85D** (+114,048 over its signed-mask result). [Exact replay](verifications/improved/dim84-85-gamma72-norm4-tail-weave/).

23 November 2026 — Delsarte–Goethals layers on D4 tail roots raise **66D to 434,387,366**, **67D to 454,068,488**, and **68D to 485,390,106** (+247,808, +929,792, and +2,052,096). [Exact replay](verifications/improved/dim66-68-dg-d4-tail-donors/).

23 November 2026 — A signed pure-tail trade raises **59D to 56,969,164** (+7), keeping all weighted and mixed families. [Exact replay](verifications/improved/dim59-p48-signed101/).

**Withdrawn.** 23 November 2026 — Independent packet choices for each signed tail raise **82D to 6,269,084,390** (+16,144) and **83D to 6,278,756,940** (+10,760). [Exact replay](verifications/improved/dim82-83-gamma72-signed-packets/).

23 November 2026 — Three-site donors on a tail diagonal raise **66D to 434,139,558**, **67D to 453,138,696**, and **68D to 483,338,010** (gains of +1,327,106, +1,335,298, and +1,409,026). Two additional atlas hyperplanes and the unused coordinate poles raise **65D to 424,177,492**. [Exact replay](verifications/improved/dim65-68-dg-diagonal-triples/).

23 November 2026 — Three-site Delsarte–Goethals replacements raise **65D to 424,169,298** (+1,310,720). The four-site count retains its theorem dependency. [Exact replay](verifications/improved/dim65-dg-three-site-donors/).

23 November 2026 — Replacing the 7,812-word ternary phase code by an exact 7,906-word one raises **86D to 8,009,440,206**, **87D to 8,161,875,776**, **88D to 13,361,878,540**, and **90D to 21,956,420,122**. The QR–Pless construction does not use the Nebe lattice. [Exact replay](verifications/improved/dim86-90-qr-pless-phase7906/).

23 November 2026 — Retaining 44 hyperplanes alongside the split-amplitude donors raises **65D to 422,858,578**, **66D to 432,812,452**, **67D to 451,803,398**, and **68D to 481,928,984**. [Exact replay](verifications/improved/dim65-68-dg-retained-atlas/).

23 November 2026 — Three omitted prefixes give **173,717,908** in 62D (+982,920), replacing the single spike layer. [Exact replay](verifications/improved/dim62-dg-three-prefixes/).

23 November 2026 — Orthogonal two-mark heads and shared parity checks raise **62D to 172,134,412**, adding **1,854,464** (+1.09%) over the preceding bound. [Exact replay](verifications/improved/dim62-two-mark-diagonals/).

**Withdrawn.** 23 November 2026 — Sharing phase occupancy across all three horizontal profiles and reallocating triple groups raises **84D to 6,292,388,112** and **85D to 6,295,120,802**. [Exact replay](verifications/improved/dim84-85-all-profiles-append/).

**Withdrawn.** 23 November 2026 — Antipodal support-code tails raise **81D to 6,251,523,810** and **84D to 6,291,169,688**. Sharing phases without sharing any horizontal point raises **85D to 6,294,162,634**. [81/84D replay](verifications/improved/dim81-84-antipodal-tail-codes/) · [85D replay](verifications/improved/dim85-shared-phase-refill/).

23 November 2026 — Four-coordinate Reed–Muller puncturing, unequal heights and shared parity checks raise **60D to 68,033,576** and **61D to 118,639,402** (+15.97% and +30.32% over the preceding bounds). [Exact replay](verifications/improved/dim60-61-rm80-puncture/).

**Withdrawn.** 23 November 2026 — Barnes–Wall-type equality-section tails improve **82D, 83D and 85D**, including **6,265,203,518 in 83D** and **6,292,777,568 in 85D**. [Exact replay](verifications/improved/dim82-85-bw16-tail-sections/).

23 November 2026 — Perturbing and reassembling Coxeter–Todd cells raises **36D to 506,628** (+252). [Exact replay](verifications/improved/dim36-ct-neutral-reheat/).

**Withdrawn.** 23 November 2026 — Half-sign tails and three separate horizontal contact graphs improve **77–85D**, including **6,281,841,864 in 84D** and **6,286,710,352 in 85D**. [Exact replay](verifications/improved/dim81-85-gamma72-half-sign/).

23 November 2026 — Coordinated Coxeter–Todd cell swaps and lifted-fibre reassignment raise **36D to 506,376**, an increase of 2,011. [Exact replay](verifications/improved/dim36-ct-multicell-fibres/).

23 November 2026 — Shared eight-site parity checks add signed supports without shrinking any old bank: **170,279,948 in 62D** and **230,159,620 in 63D**. [Exact replay](verifications/improved/dim62-63-guarded-rephase/).

23 November 2026 — Full root tails, coupled contacts and additional B-only fibres raise **77–85D**, including **6,243,307,240 in 80D** and **6,251,849,384 in 85D**. [77–80D replay](verifications/improved/dim77-80-gamma72-apn-coupled-tails/) · [81–85D replay](verifications/improved/dim81-85-gamma72-norm4-layer/).

23 November 2026 — A signed shell obtained by detaching one marked coordinate gives **166,921,228 in 62D** and **226,280,708 in 63D**. [Exact replay](verifications/improved/dim62-single-mark-square/).

23 November 2026 — A finite-field Sidon map couples the clipped Γ72 fibres to multipartite D-type root systems, raising **81–85D**, including **6,246,072,200 in 85D**. [Exact replay](verifications/improved/dim81-85-gamma72-apn-multipartite/).

23 November 2026 — Replacing whole Coxeter–Todd label cells and recomputing the heavy-vector assignments raises **36D to 504,365**, an increase of 328 over the four-cell construction. [Exact replay](verifications/improved/dim36-ct-whole-cell-response/).

23 November 2026 — Exact cross-chart shell checks let the clipped 80D construction carry a full orthogonal D4 sidecar. The resulting bounds are **6,229,251,942 in 82D**, **6,230,072,172 in 83D** and **6,231,712,632 in 84D**. [Exact replay](verifications/improved/dim82-84-gamma72-full-sidecar/).

23 November 2026 — A four-cell min-cut raises **36D to 504,037**. Orthogonal root-system sidecars extend the 80D clipped-fibre construction to **6,228,705,122 in 81D** and **6,229,187,942 in 82D**. [36D replay](verifications/improved/dim36-ct-joint-relocation/) · [81–82D replay](verifications/improved/dim81-82-gamma72-clipped-sidecars/).

23 November 2026 — Joint trine relocation raises **36D to 504,015**, and the clipped-fibre construction transfers to **77–79D**, reaching **6,225,814,200 in 78D**. [36D exact replay](https://github.com/alexlegeartis/KissingNumbers/tree/220a01c660ebe09c1a80a4a4856ee7ced7ce0803/verifications/improved/dim36-ct-joint-relocation) · [77–79D exact replay](verifications/improved/dim77-79-gamma72-clipped-fibres/).

23 November 2026 — Clipping only the blocked portions of twelve minimum-depth fibres gives **6,228,431,712 in 80D**. [Exact replay](verifications/improved/dim80-gamma72-partial-fibres/).

23 November 2026 — Coxeter–Todd pocket trades and spare-block refills raise **36D to 503,548**. A cited optimal quadruple design raises **65D to 419,000,274**. [36D exact replay](verifications/improved/dim36-ct-pocket-trade/) · [65D existence proof](verifications/improved/dim65-optimal-quadruple-layer/).

23 November 2026 — Grouped four-site designs raise **65D to 419,000,034** and **66D to 429,290,020**. The 66D layer attains the exact four-site alphabet cap. [Exact replay](verifications/improved/dim65-66-grouped-four-site-designs/).

23 November 2026 — Nested affine face trades give **429,284,740 in 66D**, **448,616,838 in 67D**, and **481,044,376 in 68D**. [Exact replay](verifications/improved/dim66-68-nested-affine-face-trades/).

23 November 2026 — The complete 126-hyperplane atlas gives **481,013,656 in 68D**. An independent seven-chart Γ72 construction raises the bounds in 77–79D, including **6,226,104,558 in 79D**. [Atlas replay](verifications/improved/dim65-68-complete-hyperplane-atlas/) · [Seven-chart replay](verifications/improved/dim77-79-gamma72-seven-charts/). Two complete trine fibres give **502,929 in 36D**. [36D replay](verifications/improved/dim36-ct-double-trine/).

23 November 2026 — Signed sparse shelves and a 24-cell head on 94 affine hyperplanes raise the verified kissing lower bounds to **448,201,606 in 67D** and **479,699,848 in 68D**, gains of 1.33% and 1.50% over the preceding repository constructions. [Exact replay](verifications/improved/dim63-68-affine-hyperplane-heads/).

23 November 2026 — Support-specific Hamming codes allow signed supports to overlap in 9 or 10 coordinates. The new bounds in 63–67D include **216,972,548** in 63D and **442,334,086** in 67D. [Exact replay](verifications/improved/dim63-67-signed-overlap/).

23 November 2026 — Internal weight-12 tags strengthen the 63D, 64D, and 66D shells. A three-cell BCH polar layer and the new equator bring 65D to **413,985,666** (+196,608). [Exact replay](verifications/improved/dim63-66-internal-tags-bch/).

23 November 2026 — A diagonally weighted Pless-frame cube improves 59D by 1,520 points to **56,969,091**. [Exact replay](verifications/improved/dim59-p48-frame-cube/).

23 November 2026 — Weight-12 bodies with axial tags add 65,536 kissing points in 66D and 24,576 in 67D. [Exact replay](verifications/improved/dim66-67-rm2-axial-weight12/).

23 November 2026 — Two alternating-checksum polar shelves add 262,144 kissing points in 65D, reaching **413,789,058**. [Exact replay](verifications/improved/dim65-rm2-polar-lift/).

23 November 2026 — A common-class 48-frame and 32-color tail give **58,665,998** in 60D (+1,814), with literal signed deletion accounting. [Exact replay](verifications/improved/dim60-p48-frame48-tail/).

23 November 2026 — One binary code supplies both dense and sparse layers, improving all six 62–67D lower bounds again. The 64D bound is **413,526,912** (+10,706,944), and three tagged weight-14 shells raise 67D to **437,513,094** (+15,308,784). [Exact replay](verifications/improved/dim62-67-rm2-selfsparse/). Run `python verifications/improved/dim62-67-rm2-selfsparse/verify.py`.

22 November 2026 — Eighty cubic cosets of RM(2,6) give 335,544,320 dense signs and improve all dimensions 62–67. The 64D lower bound is **402,819,968** (+67,021,024), and the 67D lower bound is **422,204,310**. [Exact replay](verifications/improved/dim62-67-rm2-cubic-cosets/).

22 November 2026 — The signed-owner replay corrects the 60D bound to **58,664,184** (+462 over 58,663,722), with 231 compatible ray pairs and no blockers. [Exact replay and correction](verifications/improved/dim60-p48-n12-blockers/).

22 November 2026 — Global owner migration and a second refill improve 50–60D. The 60D construction reaches 58,663,722, combining exact owner changes with the 16-head sign cube and nested tetrahedral palettes. [Exact replay](verifications/improved/dim50-60-p48-global-owner-refill/).

22 November 2026 — New signed-head exchanges and complementary tail directions improve every dimension from 49D through 60D. [Transport proof](verifications/improved/dim50-59-p48-joint-transport/). [Tail proof and replay](verifications/improved/dim54-60-p48-tail-antipodes/) · [49D proof](verifications/improved/dim49-joint-signed-exchange/).

The [62D partial sign refill](verifications/improved/dim62-partial-nonary-refill/) replays with `python verifications/improved/dim62-partial-nonary-refill/verify.py`. It checks the pinned parent, all sign overlaps, and the removal union.

The [71D single-block Γ72 refill](verifications/improved/dim71-gamma72-single-block-refill/) replays with `python verifications/improved/dim71-gamma72-single-block-refill/verify.py`. It checks the block shell and the exact replacement count.

The [77–84D half-root Γ72 proof](verifications/improved/dim77-84-gamma72-half-root-shells/) replays with `python verifications/improved/dim77-84-gamma72-half-root-shells/verify.py`. It verifies all shorter-length gates and convolves exact vertical parity shells with Leech contact counts.

The [73–82D depth-six Γ72 lattice proof](verifications/improved/dim73-82-gamma72-depth6-lattice/) replays with `python verifications/improved/dim73-82-gamma72-depth6-lattice/verify.py` (NumPy and SymPy). It reconstructs the catalogue gluing and short vertical shells, then uses exact theta coefficients and Leech norm classes to count all contacts.

The [92D variable-radius fiber proof](verifications/improved/dim92-z8-variable-radius-heads/) replays with `python verifications/improved/dim92-z8-variable-radius-heads/verify_flat.py` (Node.js for the sparse ancestor).

The [93D variable-radius fiber proof](verifications/improved/dim93-z8-variable-radius-heads/) replays with `python verifications/improved/dim93-z8-variable-radius-heads/verify_flat.py` (Node.js for the sparse ancestor).

The [Marked caps and nine-support refill](verifications/improved/dim61-62-marked-caps/) replays with `python verifications/improved/dim61-62-marked-caps/verify.py`.

The [Balanced signed nine-support refill](verifications/improved/dim63-balanced-nine-refill/) replays with `python verifications/improved/dim63-balanced-nine-refill/verify.py`.

The [62D coordinate-weighted distance upgrade](verifications/improved/dim62-coordinate-weighted-distance/) replays with `python verifications/improved/dim62-coordinate-weighted-distance/verify.py`. It reads the sixty explicit rank-16 kernels and checks every weighted difference and translated word assignment in exact arithmetic.

The [61–62D omitted-fibre construction](verifications/improved/dim61-62-omitted-fibre-spikes/) replays with `python verifications/improved/dim61-62-omitted-fibre-spikes/verify.py` and checks the exact shortened-code distances and weighted geometry.

The [66–67D mixed-depth transfer](verifications/improved/dim66-67-mixed-depth-transfer/) replays with `python verifications/improved/dim66-67-mixed-depth-transfer/verify.py`, including the Kerdock and two-tail sparse interfaces.

The [65D mixed-depth transfer](verifications/improved/dim65-mixed-depth-transfer/) replays with `python verifications/improved/dim65-mixed-depth-transfer/verify.py`, checking BCH coordinate alignment, discarded dense owners and retained GF(8) interfaces.

The [63–64D mixed-depth clones](verifications/improved/dim63-64-mixed-depth-clones/) replay with `python verifications/improved/dim63-64-mixed-depth-clones/verify.py`. This trades against the same unmodified parent stock; gains are not additive to the old clones.

The [63–64D dense owner clones](verifications/improved/dim63-64-dense-owner-clones/) replay with `python verifications/improved/dim63-64-dense-owner-clones/verify.py` and validate all altered signs and pair products. These are alternative witnesses, not an append to the GF(8) layers.

The [GF(8) norm pole replacement](verifications/improved/dim63-67-gf8-norm-poles/) improves 63–67D. Run `node verifications/improved/dim63-67-gf8-norm-poles/verify.cjs` for exact checks of the exterior cosets, the 63D section, and the new vectors.

The [signed Netto trades](verifications/improved/dim66-67-netto-signed-trades/) refine the 66D and 67D results to **342,389,574** and **355,195,404**, with exact nine-support phase and signed-triple checks.

The [exterior BCH cap bodies](verifications/improved/dim65-67-bch-exterior-caps/) raise 65D to **336,256,796**, 66D to **342,389,558**, and 67D to **355,195,391**. Replay `python verifications/improved/dim65-67-bch-exterior-caps/verify.py`; the optional Node checker establishes the scoped fixed-cap no-append result in 65D.

The [Kerdock-axis owner lifts](verifications/improved/dim66-67-kerdock-axis-owners/) replay with `python verifications/improved/dim66-67-kerdock-axis-owners/verify.py`.

The [Complementary parity six-row packings](verifications/improved/dim94-96-hexary-parity-packing/) replay with `python verifications/improved/dim94-96-hexary-parity-packing/verify.py`.

The [Delsarte–Goethals dense owners](verifications/improved/dim65-dg-dense-owners/) replays with `python verifications/improved/dim65-dg-dense-owners/verify.py`.

The [Signed tail-support Netto exchange](verifications/improved/dim66-tail-signed-nine-refill/) replays with `python verifications/improved/dim66-tail-signed-nine-refill/verify.py`.

The [64–65D partial signed fibers](verifications/improved/dim64-65-partial-nonary-signs/) replay with `python verifications/improved/dim64-65-partial-nonary-signs/verify.py`.

The [67D sign refill](verifications/improved/dim67-signed-nine-refill/) replays with `python verifications/improved/dim67-signed-nine-refill/verify.py`; its independent scalar check is `python verifications/improved/dim67-signed-nine-refill/audit.py`.

The [A2 normal fibers of Gamma72](verifications/improved/dim70-gamma72-a2-fibers/) replay with `python verifications/improved/dim70-gamma72-a2-fibers/verify.py`.

The [alternate Γ72 A2 normal embedding](verifications/improved/dim70-gamma72-alternate-a2-normals/) replays with `OPENBLAS_NUM_THREADS=1 python verifications/improved/dim70-gamma72-alternate-a2-normals/verify.py` (NumPy, SymPy, g++), counting the three pairing classes directly.
The [mixed Γ72 A2 normal embedding](verifications/improved/dim70-gamma72-mixed-a2-normals/) replays with `OPENBLAS_NUM_THREADS=1 python verifications/improved/dim70-gamma72-mixed-a2-normals/verify.py` (NumPy, SymPy, g++ and Node.js), using an exact link enumeration and harmonic identities.

The [Three-marginal Gamma72 proof](verifications/improved/dim77-85-delta-marginal/) replays with `python verifications/improved/dim77-85-delta-marginal/verify.py`.

The [88D full Pless census](verifications/improved/dim88-full-pless-chord-marks/) replays with `python verifications/improved/dim88-full-pless-chord-marks/verify.py` and a C++17 compiler. It certifies the six-column QR projection rank and enumerates the sparse weight-15 words from their unique lighter information half.

The [rooted exchange in 74–85D](verifications/improved/dim74-85-gamma72-rooted-exchange/) replays with `python verifications/improved/dim74-85-gamma72-rooted-exchange/verify.py`. It uses exact double counts at each graph root, rational triangle duals and the inherited integer recurrence. These are existence bounds.

The [finer exact Γ72 recurrence](verifications/improved/dim74-85-gamma72-fine-recurrence/) replays with `python verifications/improved/dim74-85-gamma72-fine-recurrence/verify.py`, verifies the rooted parent, and uses up to 32,768 blocks to certify the higher integer bounds in dimensions 74–85.

The [harmonic-theta 74–85D latitude bounds](verifications/improved/dim74-85-gamma72-harmonic-latitudes/) replay with `python verifications/improved/dim74-85-gamma72-harmonic-latitudes/verify.py`. The verifier rebuilds the harmonic shell identities, exact linear dual bounds and downward-rounded graph recurrence. These are existence bounds.

The [Shaped Gamma72 norm-ten latitudes](verifications/improved/dim76-85-mixed-shape-norm10/) replays with `python verifications/improved/dim76-85-mixed-shape-norm10/verify.py`.

The [Re-marked axial Pless and Steiner squares](verifications/improved/dim86-87-remarked-square/) replays with `python verifications/improved/dim86-87-remarked-square/verify.py`.

The [Oriented polyhedral norm-ten latitude](verifications/improved/dim75-76-oriented-norm10-latitudes/) replays with `python verifications/improved/dim75-76-oriented-norm10-latitudes/verify.py`.

The [latest 89D mixed matching-row construction](verifications/improved/dim89-mixed-matching-rows/) gives **15,184,866,834**; run `python verifications/improved/dim89-mixed-matching-rows/verify.py` for exact mixed pattern and inner-code checks.

The [new 88–89D signed plane and row designs](verifications/improved/dim88-89-signed-row-designs/) are verified by `python verifications/improved/dim88-89-signed-row-designs/verify.py`. This checks the support and signed-row geometry against the pinned parents.

The [94–95D mixed triality append](verifications/improved/dim94-95-mixed-triality/) replays with `python verifications/improved/dim94-95-mixed-triality/verify.py` with the true physical RS grouping.

The [94–95D adapted dodecad sign fibres](verifications/improved/dim94-95-adapted-dodecad-fibres/) replay with `python verifications/improved/dim94-95-adapted-dodecad-fibres/verify.py`, including the latest mixed and partial triality and matching layers in the compatibility checks.

The [94–95D coordinate-aligned dodecad fibres](verifications/improved/dim94-95-coordinate-aligned-dodecad-fibres/) replay with `python verifications/improved/dim94-95-coordinate-aligned-dodecad-fibres/verify.py`, checking the chosen axes, adapted sign kernels, and partial sign-fibre selections against the retained stock.

The [91–93D complementary parity Steiner append](verifications/improved/dim91-93-complementary-parity-steiner-append/) replays with `python verifications/improved/dim91-93-complementary-parity-steiner-append/verify.py`, verifying the mixed frame geometry and retained stock.

The [93D anisotropic three-row transfer](verifications/improved/dim93-anisotropic-three-row-transfer/) replays with `python verifications/improved/dim93-anisotropic-three-row-transfer/verify.py`, pinning the changed-layer verifier and latest long-head parent.

The [91–92D anisotropic three-row triality append](verifications/improved/dim91-92-anisotropic-three-row/) replays with `python verifications/improved/dim91-92-anisotropic-three-row/verify.py`, checking the literal new modes against the pinned old inventories.

The [91–93D non-Steiner triality append](verifications/improved/dim91-93-nonsteiner-triality-append/) replays with `python verifications/improved/dim91-93-nonsteiner-triality-append/verify.py`, checking all affected retained modes and the fourteen new ones.

The [93D bipartite D5 head construction](verifications/improved/dim93-z8-split-d5-heads/) replays with `python verifications/improved/dim93-z8-split-d5-heads/verify.py`. It checks 46 full Z8 fibres, the interfaces to the retained body layers, and the 1,800 new roots.

The [94–95D mixed-tetrad axis and sign fibres](verifications/improved/dim94-95-mixed-tetrad-axis-sign-fibres/) replay with `python verifications/improved/dim94-95-mixed-tetrad-axis-sign-fibres/verify.py` and a C++17 compiler. The replay checks the retained post-refinement monochrome geometry, matching modes, and actual shifted cross-frame interfaces.

The [96D adapted sign kernels](verifications/improved/dim96-adapted-dodecad-fibres/) replay with `python verifications/improved/dim96-adapted-dodecad-fibres/verify.py`. Each kernel is reconstructed from its active projection equations, checked at minimum Hamming distance three, and checked against the unchanged post-RS stock.

The [96D mixed-tetrad axis and sign fibres](verifications/improved/dim96-mixed-tetrad-axis-sign-fibres/) replay with `python verifications/improved/dim96-mixed-tetrad-axis-sign-fibres/verify.py` and a C++17 compiler. The replay checks same-frame and off-frame signs against the retained mixed layers and verifies geometric compatibility with the adapted monochrome stock.

The [96D row-alphabet repack](verifications/improved/dim96-mixed-tetrad-row-alphabet-repack/) replays with `python verifications/improved/dim96-mixed-tetrad-row-alphabet-repack/verify.py` and a C++17 compiler, checking the prior mixed layer and the revised axis alphabets.

The [96D joint dodecad fibres](verifications/improved/dim96-joint-dodecad-fibres/) replay with `python verifications/improved/dim96-joint-dodecad-fibres/verify.py`, checking individual axis words and their Hamming-syndrome sign fibres against all active projections.

The [post-RS partial-fibre packings](verifications/improved/dim94-96-post-rs-partial-fibres/) replay with `python verifications/improved/dim94-96-post-rs-partial-fibres/verify.py`, checking each explicit set of axis words directly against the repacked and untouched interfaces.

The [164-word axis-code repack](verifications/improved/dim89-96-rs-axis-code-repack/) replays with `python verifications/improved/dim89-96-rs-axis-code-repack/verify.py`, regenerating the restricted Reed–Solomon code and checking every replacement eligibility and count in 89D and 91–96D.

The [96D partial triality fibre append](verifications/improved/dim96-partial-triality-fibres/) replays with `python verifications/improved/dim96-partial-triality-fibres/verify.py`. It directly checks actual retained axis words and all old and new interfaces.

The [96D affine-phase append](verifications/improved/dim96-affine-phase-projections/) replays with `python verifications/improved/dim96-affine-phase-projections/verify.py`, verifying projected affine codes across all interfaces with the earlier mixed and hexary patterns.

The [96D mixed triality append](verifications/improved/dim96-mixed-triality-six-rows/) replays with `python verifications/improved/dim96-mixed-triality-six-rows/verify.py` and checks the pinned grouped roots, flat and Reed–Solomon interfaces.

The [94–95D matching-row append](verifications/improved/dim94-95-matching-row-append/) replays with `python verifications/improved/dim94-95-matching-row-append/verify.py` and checks the pinned Golay, flat and Reed–Solomon interfaces.

The [91–93D triality and matching-row transfer](verifications/improved/dim91-93-triality-matching-transfer/) replays with `python verifications/improved/dim91-93-triality-matching-transfer/verify.py` against pinned sparse and axis code inputs.

The [86/87/90D rotated plane trades](verifications/improved/dim86-87-90-rotated-plane-trades/) replay with `python verifications/improved/dim86-87-90-rotated-plane-trades/verify.py`.

The [88D axial Pless construction](verifications/improved/dim88-axial-pless/) replays with `python verifications/improved/dim88-axial-pless/verify.py`.

The [86–87D axial Pless construction](verifications/improved/dim86-87-axial-pless/) replays with `python verifications/improved/dim86-87-axial-pless/verify.py`.

The [86–87D QR48 chord sections, Pless phases and E8 poles proof](verifications/improved/dim86-87-ternary-chord-sections/) replays with `python verifications/improved/dim86-87-ternary-chord-sections/verify.py`.

The [91–93D flat six-/seven-row parity layers proof](verifications/improved/dim91-93-flat-parity-extensions/) replays with `python verifications/improved/dim91-93-flat-parity-extensions/verify.py`.

The [94–96D BCH flat syndrome gluing proof](verifications/improved/dim94-96-bch-flat-phase/) replays with `python verifications/improved/dim94-96-bch-flat-phase/verify.py`.

The [94–96D paired-group BCH append](verifications/improved/dim94-96-bch-paired-group-append/) replays with `python verifications/improved/dim94-96-bch-paired-group-append/verify.py`.

The [91D asymmetric head-plane proof](verifications/improved/dim91-z8-asymmetric-planes/) runs with `python verifications/improved/dim91-z8-asymmetric-planes/verify_flat.py` (Node.js for the inherited sparse layer). Its analytic alternative head assignments in 91–93D are checked by `heads_analytic.py`.

The [expanded 92D variable-radius proof](verifications/improved/dim92-z8-variable-radius-heads-continuation/) replays with `python verifications/improved/dim92-z8-variable-radius-heads-continuation/verify_flat.py` (Node.js for the sparse ancestor).

The [expanded 93D variable-radius proof](verifications/improved/dim93-z8-variable-radius-heads-continuation/) replays with `python verifications/improved/dim93-z8-variable-radius-heads-continuation/verify_flat.py` (Node.js for the sparse ancestor).

The [95D 108-head proof](verifications/improved/dim95-e7-108-heads/) checks all 5,778 head pairs and the unchanged sparse-layer bounds. Run `python verifications/improved/dim95-e7-108-heads/verify.py`.

The [signed nine-support layers](verifications/improved/dim61-66-nonary-affine-caps/) replay with `python verifications/improved/dim61-66-nonary-affine-caps/verify.py`; the original body stocks are inherited unchanged.

The [variable-puncture Golay supports proof](verifications/improved/dim88-89-golay-variable-punctures/) replays with `python verifications/improved/dim88-89-golay-variable-punctures/verify.py`.

The [flat Reed–Solomon layers proof](verifications/improved/dim92-96-flat-rs-layers/) replays with `python verifications/improved/dim92-96-flat-rs-layers/verify_flat.py`.

The [two-color 89D latitude replay](verifications/improved/dim89-two-color-latitudes/) checks all 91 cross-fiber pairs and the unchanged sparse layer. Run `python verifications/improved/dim89-two-color-latitudes/verify.py` (with Node.js installed).

The [enlarged 92–96D outer lists](verifications/improved/dim92-96-shifted-dodecacode-outer-extension/) have two exact replays: `node verifications/improved/dim92-96-shifted-dodecacode-outer-extension/verify.js` and `python verifications/improved/dim92-96-shifted-dodecacode-outer-extension/verify_shifted.py`.

The [shifted-dodecacode replay](verifications/improved/dim92-96-shifted-dodecacode/) checks all three quotient maps, the 637 rescued outer pairs across three lists, and all remaining pairs. Run `node verifications/improved/dim92-96-shifted-dodecacode/verify.js`.

The [90D/91D rotated-square replay](verifications/improved/dim90-91-a2-rotated-square/) checks all 15,180 triples of the 46-point Steiner system and the 3,465 surviving support blocks, 128 even signs per support, symbolic geometry, and root-layer counts. Run `python3 verifications/improved/dim90-91-a2-rotated-square/verify.py`.

The [shortened Golay–dodecacode replay](verifications/improved/dim88-95-golay-shortening/) verifies the 629-pattern 88D/89D construction and larger 92–95D pattern lists, and checks a shortened dodecacode and all distances in the 144 binary signs. Run `node verifications/improved/dim88-95-golay-shortening/verify.js`.

The [92–96D Golay–dodecacode augmentation](verifications/improved/dim92-96-golay-dodecacode/) verifies three outer pattern lists (309, 938 and 2,583 patterns) and their two exact inner codes. Run `node verifications/improved/dim92-96-golay-dodecacode/verify.js`; the proof checks compatibility with the pinned dense, Reed–Solomon and root layers without enumerating billions of points.

**Earlier 37D certificate** · **544,666** (+192 over the radical-family proof). The [12-flat repacking](verifications/improved/dim37-qr-flat-repack/) replaces 384 octad phases by 576 points, checking every new pair and all inherited-layer interfaces exactly.

Preceding 37D: **544,474**, 10,610 above the original QR construction. The [radical-layer verification](verifications/improved/dim37-qr-radical-families/) checks all 57,797,376 new-layer pairs and exact cross-layer bounds.

Intermediate 37D: **536,440** (+2,576), with 720 stars replacing 576 roots and a further 2,432 seven-site points. Independent exact [sparse-layer checks](verifications/improved/dim37-qr-shared-stars/) cover all affected pairs and the signed-root ledger.

**Earlier 38D certificate** · **652,076** (+4). The [octad-switch verification](verifications/improved/dim38-qr-octad-switches/) checks the ten replacements and all final support pairs, and independently regenerates the signed stars and root deletions. The 31 dense fibres are unchanged and replayed.

The latest 36D construction gives **502,902** (+81) by switching individual Coxeter–Todd triangles and refilling the three-block layer. The two replays check the quotient geometry and 792,834,848 explicit pairs involving changed points. [36D triangle switch proof](verifications/improved/dim36-ct-triangle-refill/).

The preceding 36D result of **502,821** (+54) replays all 13,002,450 outer coset pairs. [36D phase proof](verifications/improved/dim36-ct-nonlocal/).

The preceding 38D result of **652,044** (+8,208) replays all 465 inter-fibre comparisons. The signed star replay checks every added star and the 128 root deletions. [38D offset proof](verifications/improved/dim38-qr-free-offsets/) · [38D star trade](verifications/improved/dim38-qr-star-trades/).

Preceding 37D and 38D: **533,864** and **643,836**, gains of 27,155 and 32,038. The [QR compression proof](verifications/improved/dim37-38-qr-merge/) checks the complete dense and sparse layers, all product classes in two formulations, and an optional full dense-pair expansion.

Earlier 36D and 37D: **502,767** and **506,709**, gains of 945 and 1,071. The [Coxeter–Todd cell proof](verifications/improved/dim36-37-ct-cell-rebuild/) checks short-shell enumerations, all 12,992,253 equator coset pairs, and all 1,140,333 relevant latitude coset pairs in two exact replays.

Preceding 38D: **611,798**, a gain of 160. The [triangular Hamming proof](verifications/improved/dim38-triangle-hamming/) gives two exact coordinate reconstructions and changed-pair checks, inheriting the unchanged Leech minimum-norm argument.

A [root–star matching exchange](verifications/improved/dim33-root-star-exchange/) raises the repository construction to **370,556 in 33D**, +28. This remains below [P. Carder's reported 370,568](https://doi.org/10.5281/zenodo.24577265). The certificate checks all 68,655,689,290 final pairs at common squared norm 32.

The earlier 33D witness has **370,528** points, up 112. The complete signed geometry checks the dense code, the full octad layer and every explicit point. [33D refill proof](verifications/improved/dim33-joint-signed-refill/).

The preceding 33D witness has **370,416** (+8). Two [exact replays](verifications/improved/dim33-octad-switches/) check the octad switches, all exceptional interactions and the signed-root ledger.

**Earlier 34D certificate** · **391,004** (+12). The [octad-switch proof](verifications/improved/dim34-octad-switches/) checks the support and root ledgers, integer angles and all 391,004 distinct coordinates of exact rank 34.

**Earlier 35D certificate** · **415,360** (+2). The [exact replay](verifications/improved/dim35-joint-star-root/) checks all five layers and the chosen star/root replacement in exact integer arithmetic.

Preceding 35D: **415,358** (+22). The [octad-switch proof](verifications/improved/dim35-octad-switches/) has two independent integer replays of the changed supports, all sparse layer interactions and the dense code.

Preceding 35D: **415,336**, two above its predecessor. The [shared-root proof](verifications/improved/dim35-shared-root-heads/) checks the complete code and support layers and a separate expansion verifies all 67,258,188 changed/anchor pairs.

**Earlier 28D certificate** · **223,528**, 32 above Takhanov’s pinned construction. The [E8 root exchange](verifications/improved/dim28-takhanov-root-exchange/) checks all **24,982,271,628** unordered final pairs and separately verifies the 320-for-288 exchange in signed int64.

Earlier 29D: **232,244**. The [four-body restoration](verifications/improved/dim29-four-body-restore/) inherits 232,234 rows from the 232,242 witness. Signed integer comparisons validate all ten changes at squared norm 128 with dot maxima 64.

Preceding 29D: **232,242**. The [shared tail-antipode splice](verifications/improved/dim29-shared-tail-reflection/) inherits 232,232 rows from the pinned 232,236 witness, removes four rows and checks all ten additions against the retained stock and each other with signed integer arithmetic. Both maxima are 64 at norm squared 128.

A [two-colour midpoint switch](verifications/improved/dim29-kempe-tail-switch/) gives **232,236 in 29D**, six above [Takhanov’s 232,230](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2) and 79 above our preceding witness. It reorients 3,792 full antipodal fibres and replaces six singletons with pairs. The replay rebuilds and checks all 7,596 new rows against the 224,640 retained rows and each other; both inner-product maxima are exactly 64 at squared norm 128. Retained–retained pairs are inherited in the default verifier; the `--full` replay also checked all 26,966,663,730 distinct final pairs directly.

The earlier 29D witness has **232,157** points, 3 above the previous certificate and 4 above Takhanov’s pinned release. The direct integer replay checks all 3,250,156 donor–incumbent products and 91 donor pairs; `--full` checks all **26,948,320,246** final unordered pairs. [14-for-11 even-grid exchange](verifications/improved/dim29-even-grid-exchange/).

The preceding 30D witness has **248,506** points. The verifier checks all **30,877,491,765** unordered pairs and independently checks every pair involving one of the 340 insertions. [30D midpoint packing](verifications/improved/dim30-row-midpoint-packing/)

The preceding 30D witness has **248,416** points, a gain of 65. The verifier checks all **30,855,130,320** unordered pairs and rebuilds the exact 456-for-391 exchange. [30D reflected unions](verifications/improved/dim30-reflected-certificate-unions/)

The preceding 30D witness has **248,351** points, a gain of 62 over 248,289. The verifier checks all **30,838,985,425** unordered pairs and rebuilds the 188-for-126 exchange. [30D contact-sum proof](verifications/improved/dim30-contact-sum-exchanges/).

The joint midpoint package verifies **251,524** in 31D and the preceding 30D witness of **248,289**. [Joint midpoint proofs](verifications/improved/dim30-31-midpoint-exchanges/).

**Earlier 39D certificate** · **783,484** (+16). The [body-permutation and octad-parity certificate](verifications/improved/dim39-qr-body-parity-783484/) proves the exact QR-fibre distances, recalculates all sparse sign choices, and verifies root and star compatibility.

Earlier body embedding: [783,468](verifications/improved/dim39-qr-three-coordinate-heads/).

Earlier 39D: **774,972** (up 5,120). The [five-head QR verification](verifications/improved/dim39-qr-pentapolar/) checks the shortened kernel, all fibre distance minima, all sparse supports, and exact sparse–dense angular inequalities.

The 44D verifier checks a 48D Gram matrix, an extremal lattice minimum and a complete 1,656-point section. Spherical moments and exact class distances certify all 4,940,961 projected points. [Witness and replay](verifications/improved/dim44-d4-section/).

The 41D–43D affine-shell verifier reconstructs every family from its Gram matrix and residue. Short-difference enumerations and direct integer products certify the angles. [Witnesses and full replay](verifications/improved/dim41-43-affine-sections/).

**40D, provenance.** Smart’s octads with published Edel–Rains–Sloane layers gave the external **1,139,120** and previously surpassed our P48q construction at **1,126,365**. Only the subsequent +39 comes from our [QR48 central-word split with an exact forty-daughter shell](verifications/improved/dim40-qr-central-split/). The older **1,092,000** belongs to [Dorofeev–Sun–Wang](https://arxiv.org/html/2607.20359v4). [External comparator replay](verifications/recovered/dim40-smart-ers/).

The historical 40D P48q construction gave **1,126,365** with a joint short-layer exchange in the \(P_{48q}\) complement. The replay proves the lattice minimum, enumerates the 1,084,590-point affine core and checks all remaining unordered pairs. [40D P48q proof](verifications/improved/dim40-p48q-affine-refill/).

The \(P_{48n}\) construction gave **1,126,327** with an alternate affine centre and thirteen individual short-shell points. Its two replays check the gluing geometry and enumerate the affine core. [40D P48n proof](verifications/improved/dim40-affine-centre-refill/).

The preceding 40D result gave **1,126,322** with eight minimum-shell points. Exact verification checks all 9,010,512 new–old products and all 28 new–new products. [40D affine shell proof](verifications/improved/dim40-affine-shells/).

**Earlier 26D certificate** · **201,214** (two above Takhanov v0.2). The [ambient guard rebuild](verifications/improved/dim26-ambient-guard-rebuild/) certifies the 111-for-113 exchange in integer arithmetic and checks every retained pair with `--full`.

Retained 26D and 27D certificates give **201,188** and **209,884**, respectively **8 and 22 above** pinned PackingStar. Takhanov’s later release gives **201,192** and **210,108**. The [radical-orbit and E8 head-frame proofs](verifications/improved/dim26-27-radical-orbits/) reconstruct the 160-for-152 and 238-for-216 exchanges and check all **20,238,205,078** and **22,025,541,786** final unordered pairs exactly. Run `python verifications/improved/dim26-27-radical-orbits/verify.py` and `python verifications/improved/dim26-27-radical-orbits/negative_controls.py`. [Takhanov’s release](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1)

The alternate **201,192**-point 26D witness passes complete integer and rational verification. Fixed-projection verifiers cover the two Takhanov witnesses and the 26D alternate. [26D and 27D research](research/26_27_native_projection_obstructions_20261118/)

Retained 30D: **248,212**, +32 over the retained native design and +220 over pinned PackingStar. The [exact certificate-union proof](verifications/improved/dim30-certificate-unions/) reconstructs 52 additions and 20 removals and checks all **30,804,474,366** final unordered pairs. Run `python verifications/improved/dim30-certificate-unions/verify.py` and `python verifications/improved/dim30-certificate-unions/negative_controls.py`. The [native-design package](verifications/improved/dim29-30-native-partial-design/) retains the 231,814-point 29D repository certificate and the 248,180-point 30D certificate.

**Earlier 61–66D certificate** · [61/62/66 affine subcodes](verifications/improved/dim61-62-66-affine-reconstruction/) and [63–65 affine subcodes and explicit section](verifications/improved/dim63-65-affine-reconstruction/) extend the retained parent proof. The SOTA runner executes both new proofs and the unchanged parent geometry.

Retained 31D: **251,420**, with [annealed-design proof](verifications/improved/dim31-annealed-design/). Run `python verifications/improved/dim31-annealed-design/verify.py`. The historical checkpoints below remain valid.

13 November 2026 continuation: [31D joint design](verifications/improved/dim31-joint-design/) gives **251,396**, +1 over the retained 251,395 certificate and +142 over the pinned PackingStar release. Full exact final geometry covers **31,599,848,710** unordered pairs, and direct int64 exchange checks verify all added-point interactions. Run `python verifications/improved/dim31-joint-design/verify.py`.

13 November 2026: the [30D Leech–Sloane section](verifications/improved/dim30-leech-sloane-section/) and [31D Leech–Sloane module](verifications/improved/dim31-leech-sloane-module/) give **248,084** and **251,395**, 92 and 141 above PackingStar's pinned November 11 release. Complete exact final geometry covers **30,772,711,486** and **31,599,597,315** unordered pairs. Separate integer checkers rebuild the full 2,564-point recipe, verify its section and exact orientations, reconstruct the pinned sources and check every inserted-point interaction. Four malformed-input controls and complete manifests are replayed. The earlier [248,020-point Barnes–Wall package](verifications/improved/dim30-bw14-module/) remains available. The [fresh comparison](common/source_review_20261113_26_31.json) records the remaining 26D/27D gaps.

The 13 November continuation has three new verification routes. The [Coxeter–Todd orbit exchange](verifications/improved/dim36-37-orbit-exchange/) gives **501,822 in 36D** and **505,638 in 37D**. Its fresh replay reconstructs the source proof and checks every interaction involving the added phase orbits; malformed witnesses, including a correctly counted but geometrically invalid restored orbit, are rejected.

The [extended Gamma72 moments](verifications/improved/dim68-69-gamma72-extended-moments/) give **471,886,208 in 68D** and **746,325,051 in 69D**. Two independent standard-library proofs enumerate the complete 162,969-profile D7 domain, rebuild the nested D4 orientation objective and exact moment rows, check rational duals and all geometric pair types, and validate the two additional 69D poles. Thirteen production rejection controls pass. The published Gamma72 minimum, shell population and spherical 11-design remain explicit inputs.

The [compatible-sign-family package](verifications/improved/dim61-67-compatible-sign-families/) supplies the new 61–67D bounds. The default replay freshly checks finite code/support/sign conditions and the layer formulas. Its independent 67D checker constructs the 49 added affine classes by filtering all 65,536 sign words, validates 357 reordered parent classes, and checks 115,998,720 exact sign-pair products; the new count is **355,095,446**. In 66D and 67D, direct checks of every retained parent-support pair replace reliance on the full 73-bit parent-code minimum. The historical billion-word replay remains available in its retained package; the new construction is checked through its actual retained supports.

The 13 November [signed P48 refill](verifications/improved/dim49-60-p48-signed-refill/) improves all 49–60D bounds, reaching **58,631,571 in 60D**. The class model permits individual signed vectors without an antipodality requirement. Verification checks complete finite classes, all changed and retained interactions, full-coordinate ownership and tail geometry; the reusable new class also has an independent scalar-integer all-pairs replay. Published P48 minimum and shell population remain inputs.

The 13 November [69D slice-compression proof](verifications/improved/dim69-gamma72-head-compression/) establishes **743,522,304** points, **54,069,382 (+7.8424%)** above the preceding certificate. Two standard-library exact checkers independently reconstruct all 1,681 profiles, 16 averaging orbits, 10 moment rows and 55 geometric pair types. Published Gamma72 minimum, shell population and design facts are explicit premises; the certificate proves a favorable orientation exists.

The 12 November [28D/29D sextet continuation](verifications/improved/dim28-29-november-sextets/) gives **222,120** and **231,776**, respectively **16** and **2** above PackingStar’s November 11 files. Complete exact integer geometry covers every unordered pair; direct-int64 changed-pair checks and four rejection controls are included. At that date 26D, 27D, 30D and 31D remained below that release; the November 13 campaign above subsequently reclaimed 30D and 31D.

The 8 November [31D latitude-contact exchange](verifications/improved/dim31-latitude-contact-exchange/) gives **251,200** points, four above the preceding repository certificate. Both complete exact pair proofs cover all 31,550,594,400 unordered pairs. One uses direct integer arithmetic without antipodal compression; reconstruction, all changed-pair checks and semantic rejection controls are included. This proof assumes no lattice minimum or unenumerated population. The source-comparison scope is recorded separately.

The 8 November [pointwise P48 refill](verifications/improved/dim49-60-p48-pointwise-refill/) gives twelve improved 49–60D bounds, including **58,627,711 in 60D**. Its portable replay uses two exact head implementations, every added/retained and added/added pair, full-coordinate ownership, complete direction/pole checks and an algebraic lift proof. Twelve rejection controls test malformed inputs. Published P48 minimum six and shell population 52,416,000 remain inherited; the full lifted code is not expanded.

The 6 November [840-direction lift](verifications/improved/dim60-antipodal840-lift/) gives **58,543,525 in 60D**. Its replay checks all direction/pole/base-class pairs, 420 isometries and all selected mother-line disjointness. The 52,416,000-point P48 shell population and minimum six remain published inputs; the full lifted code is not expanded.

The 29 October [joint-refill certificates](verifications/improved/dim27-31-joint-refills/) give 209,807, 221,988, 231,697, 247,972, 251,188 in 27–31D, respectively, exceeding PackingStar by 47, 124, 21, 5, 19. Complete exact all-pairs checks and direct-int64 inserted-point checks pass. Binary32 and binary64 replays, pinned-source rebuilds and six rejection controls are supplied. Corrected sextet symmetries reclaim 28D and strengthen three further dimensions.

The retained synchronized 28 October 26–31D results use the new
[asymmetric exchanges](verifications/improved/dim26-30-asymmetric-exchanges/),
[27D quadratic module](verifications/improved/dim27-quadratic-normal-module/)
and [31D normal-module exchange](verifications/improved/dim31-normal-module-exchange/).
Their full coordinate checks establish every norm, distinctness condition and
point-pair inequality, including unpaired points. These replace the current
routes for the retained residual-completion certificates.

The further 28 October 33–37D continuation adds shared root-star deletions in
33–35D and five phase orbits in 36–37D, preserving every latitude body. Both
proof representations and deliberate rejection controls pass. These gains
are 8, 8, 20, 15 and 15 points over the preceding repository certificates.

The 28 October 38D continuation gives **611,522** points (+1,128). The
[small constructive recipe](verifications/improved/dim38-joint-latitudes/refill/README.md)
replaces the latitude layer and deletes 120 caps. Both exact proof
representations replay all retained layers; the independent coordinate
representation checks all 22,147,840 distinct latitude pairs. Reconstruction
is deterministic and both verifiers reject four certificate corruptions.

The 28 October 43D continuation reaches 2,919,782 (+39) by continuous head placement. Two independent exact representations check the complete tiny layer; the complete-family population inputs remain documented in the [43D continuation](verifications/improved/dim41-46-p48-heads/continuation43/README.md).

The further 28 October continuation strengthens 49–63D and 66–68D. The P48 replay now checks the 7,783-line base. `dim61-68-95-96-code-layers/verify_continuation.py` replays the weight-eight bridge, parity-compatible sections and complete quadruple designs, and the package default replay includes all of them. The 64D parent was also freshly enumerated and checked.

The 28 October P48 refilling certificate improves 49–60D. `verify_october.py` also runs `verify_refilled.py`: full int64 base/isometry checks and an independent exact binary64/full-coordinate replay. `scripts/refill_family.py` reconstructs every family array from the exhibited base.

The 27 October [26–31D residual completion package](verifications/improved/dim26-31-residual-completions/) supersedes the earlier 26–31D packages. Its default replay checks all supplied coordinates independently, including a self-contained shell lemma, and uses exact quadratic-field arithmetic for the final 30D/31D pure tails. Historical packages remain reproducible. No new worldwide record survey is asserted.

## Current verification scope

29 December 2026 — [Shortening QR48 on a dodecad](verifications/improved/dim38-39-dodecad/) gives **775,548 in 38D** and **1,016,212 in 39D**. A square and an octahedron carry 40 and 56 translates of a 36-bit code with 8,192 words. Each bound rises by **64,512 points**.

29 December 2026 — [A second fit of the 18 short-body families](verifications/improved/dim42-eighteen-families/) raises **42D to 1,994,419** (+37). The exact CPU checks for both 41D and 42D now use AVX2 when available.

29 December 2026 — [A wider exchange in the projected P48q section](verifications/improved/dim41-42-neighbor-exchanges/) raises **41D to 1,460,172** (+12). The fit now moves 2,923 neighbors across three body radii.

29 December 2026 — [Choosing root signs separately](verifications/improved/dim31-35-e8-signed-cycles/) raises the bounds to **277,618 in 31D**, **457,348 in 34D** and **486,996 in 35D**. These exceed the [LoopOPT table](https://github.com/YUYING07/LoopOPT/blob/2b988c1d7127a49767b2a64466d7b45f3e04d2b1/assets/kissing-numbers/comparison.md) by **12**, **814** and **4,792** points.

29 December 2026 — [A new layer in 34D and a rebuilt 35D code](verifications/improved/dim34-35-e8-tail-exchange/) raise the lower bounds to **457,340** and **486,980**. These exceed [Yu’s LoopOPT counts](https://github.com/YUYING07/LoopOPT/blob/2b988c1d7127a49767b2a64466d7b45f3e04d2b1/assets/kissing-numbers/comparison.md) by **806** and **4,776** points.

29 December 2026 — [Joint exchanges on four E8 blocks](verifications/improved/dim33-35-e8-joint-exchanges/) raise the bounds to **442,810 in 33D**, **457,070 in 34D** and **486,836 in 35D**. The gains over [the updated LoopOPT archive](https://github.com/YUYING07/LoopOPT/blob/2b988c1d7127a49767b2a64466d7b45f3e04d2b1/assets/kissing-numbers/comparison.md) are **280, 536 and 4,632** points.

29 December 2026 — [Moving equal roots on four E8 blocks](verifications/improved/dim33-35-e8-flexible-triangles/) raises the bounds to **442,754 in 33D**, **457,038 in 34D** and **486,564 in 35D**. The gains over [Yu’s updated LoopOPT bounds](https://github.com/YUYING07/LoopOPT/blob/8ef4d20c1408b97438bc57200bfe24f7c7425047/assets/kissing-numbers/comparison.md) are **224, 504 and 4,424** points.

29 December 2026 — [Partial triangles on four E8 blocks](verifications/improved/dim33-35-e8-partial-triangles/) give **442,594 in 33D**, **456,590 in 34D** and **482,228 in 35D**, improving [Yu’s updated LoopOPT bounds](https://github.com/YUYING07/LoopOPT/blob/8ef4d20c1408b97438bc57200bfe24f7c7425047/assets/kissing-numbers/comparison.md) by **64, 56 and 88** points.

29 December 2026 — [Trimming one triangle on a single heavy line](verifications/improved/dim32-e8-trimmed-triangle/) raises **32D to 431,848**, eight above [Yu’s LoopOPT result](https://github.com/YUYING07/LoopOPT/blob/main/assets/kissing-numbers/comparison.md). The four-root layer gains 16 points and the triangle layer loses eight.

29 December 2026 — [A joint rotation of 19 new rays and the outer families](verifications/improved/dim43-45-wider-exchanges/#44d) raises **44D to 4,940,980** (+2). An optional integer GPU filter accelerates the exact pair checks.

29 December 2026 — [Reoriented triangles on four E8 blocks](verifications/improved/dim36-e8-reoriented-triangles/) raise **36D to 547,416** (+9,280). Trimming four triangle products admits 16 more words, giving 7,584 three-root products on twelve lines. The coordinate check covers all 149,831,864,820 pairs. Run `python run_all.py --sota --quick --only dim36-e8-reoriented-triangles` for the integer product proof.

29 December 2026 — [Exchanges of E8 root products](verifications/improved/dim31-35-e8-exchanges/) give **277,606 in 31D**, **442,386 in 33D**, **456,470 in 34D** and **482,028 in 35D**, beating [Yu’s LoopOPT bounds](https://github.com/YUYING07/LoopOPT/blob/main/assets/kissing-numbers/comparison.md) by **8, 16, 16 and 32** points. A noncongruent **32D** code matches Yu’s **431,840**.

28 December 2026 — [Orbit replacement on the Leech shell](verifications/improved/dim25-orbit-replacement/) raises **25D to 197,601** (+1 over Ma). Replacing 55 of 66 split sites gives 11 triangles and 11 paths. Two exact checks of all 19,522,978,800 pairs count 435,574,658 contacts at 60 degrees.

28 December 2026 — [Sign orbits in a 13-dimensional section](verifications/improved/dim29-sign-orbits/) raise **29D to 232,936** (+4). Replacing 436 points by 440 gives an antipodal configuration. A separate indexed family has at least $2^{411}$ pairwise noncongruent configurations of this size.

28 December 2026 — [Order-seven orbits and independent matchings](verifications/improved/dim31-sevenfold-rematching/) give **277,590 in 31D** (+512). [An antipodal exchange](verifications/improved/dim30-antipodal-exchange/) gives **249,860 in 30D** (+4). Both coordinate checks cover every pair. [Independent exchanges in 29D](research/29-independent-switches-20261228/) give at least $2^{321}$ pairwise noncongruent configurations of **232,932** points.

27 December 2026 — [A 17-coordinate projection](verifications/improved/dim38-projected-line/) raises the 38D lower bound to **711,036**, up **384**. New square offsets and four parity equations allow 1,024 sign vectors on one projective line. The coordinate check covers all 252,785,741,130 pairs. Run `python run_all.py --sota --quick --only dim38-projected-line` to replay the proof.

27 December 2026 — [A class of 16,500 signed P48p heads](verifications/improved/dim49-59-p48-exchanges/) and exchanges between tail lines improve all eleven bounds in 49–59D. In 56D we reach **54,382,653**, up **20,626** from [Joshua Smandych’s PR #6](https://github.com/alexlegeartis/KissingNumbers/pull/6). In 59D we reach **57,311,506**, up **135,388** from the previous repository result. Run `python run_all.py --sota --only dim49-59-p48-exchanges` to verify the eleven configurations.

27 December 2026 — [Five sign cosets](verifications/improved/dim38-five-sign-cosets/) raise the 38D lower bound to **710,652**. Puncturing a binary code of distance six gives 640 sign rows on a projective line, up from 512. A separate coordinate check covers all 252,512,777,226 pairs. Run `python run_all.py --sota --quick --only dim38-five-sign-cosets` to replay the proof.

27 December 2026 — [Independent matchings on heavy lines](verifications/improved/dim31-e7-line-matchings/) give **277,078 points in 31D**, up **1,352** from 275,726. Each heavy line can keep its own compatible edges. The coordinate check covers all 38,385,970,503 pairs, and the shell test rules out further single insertions.

27 December 2026 — [Cycle matchings in 31D](verifications/improved/dim31-e7-hexagons/) give **275,726 points**, up **19,210** from 256,516. Trading 64 points for 80 raises the first E7 section result of 275,710 by 16. The coordinate check covers all 38,012,275,675 pairs. No further point from this lattice shell fits.

27 December 2026 — [Split triangles on four E8 blocks](verifications/improved/dim32-e8-split-triangles/) raise 32D by 976 to **431,824**. Choosing orientations separately on the eight antipodal pairs of a heavy label admits 529 extra four-root words. Both orientations are necessary in 256 comparisons. A direct integer check covers all 93,235,767,576 pairs.

27 December 2026 — [Two alternating forms on four E8 blocks](verifications/improved/dim32-e8-alternating-forms/) raise 32D by 2,368 to **430,848**. The two forms generate 2,880 four-root words. Allowing a different triangle orientation at each heavy position makes room for 468 more words. A direct integer check covers all 92,814,784,128 pairs.

27 December 2026 — [Three-root packets on four E8 blocks](verifications/improved/dim33-35-e8-packets/) give **439,490 in 33D**, **455,110 in 34D** and **481,100 in 35D**, gains of **8,960**, **22,274** and **24,628**. Each packet contributes 128 points. An independent coordinate check covers all 315,866,203,250 pairs across the three configurations. Run `python run_all.py --sota --quick --only dim33-35-e8-packets` to replay the product proof.

27 December 2026 — [Three active octads in 31D](verifications/improved/dim31-three-octads/) give **256,516 points**, a gain of **1,364** over the previous 255,152. All three octads contribute groups of midpoint replacements. Python and C++ independently check all 32,900,100,870 pairs.

27 December 2026 — [Tournaments on four E8 blocks](verifications/improved/dim32-34-e8-tournaments/) raise 32D by 7,936 to **428,480**. The 1,600 representatives determine both the four-root words and the triangle orientations. A separate check shows that the 32D set admits no further point from its lattice shell. Orthogonal extensions give **430,530 in 33D** and **432,836 in 34D**.

27 December 2026 — [A 37D exchange](verifications/improved/dim37-two-octad-extension/) replaces 57 octads by 59 and selects new stars. Two additional octads gain 256 points and two fewer reciprocal pairs cost eight. The result is **601,356 points**, up 248. Run `python run_all.py --sota --quick --only dim37-two-octad-extension` to check the exchange.

27 December 2026 — [Sign layers on projective lines](verifications/improved/dim38-40-projective-sign-layers/) give **710,524 in 38D**, **951,700 in 39D** and **1,355,696 in 40D**. The new points use 18 or 19 axes of a single line. Parity checks and a rational rotation allow gains of 512, 1,024 and 4,096 over the preceding constructions. Run `python run_all.py --sota --quick --only dim38-40-projective-sign-layers` for all three bounds.

27 December 2026 — [Four E8 blocks](verifications/improved/dim32-34-four-e8-blocks/) give **420,544 in 32D**, up **67,520** from 353,024. The full 32D section extends to **423,042 in 33D** and **426,054 in 34D**. The certificate checks every product of lift sets. An independent coordinate check covers all unordered pairs in each dimension.

27 December 2026 — [A 35D exchange](verifications/improved/dim35-reciprocal-star-exchange/) replaces 58 full octads and raises the number of reciprocal star pairs from 50 to 51. The new bound of **456,472** adds 4 points. Run `python run_all.py --sota --quick --only dim35-reciprocal-star-exchange` to check both the starting configuration and its replacement.

27 December 2026 — [Two projective lines](verifications/improved/dim38-40-two-projective-lines/) give **710,012 in 38D**, **950,676 in 39D** and **1,351,600 in 40D**. Seven orbits yield 5,415 octads in 40D. Shortening at one or both points at infinity gives 4,332 and 3,477 octads. The gains over the preceding repository certificates are 14,212, 64,712 and 80,960. Run `python run_all.py --sota --quick --only dim38-40-two-projective-lines` for the three bounds. The optional search check proves a maximum within the specified symmetry group.

26 December 2026 — [Leech shell deformations and exchanges](verifications/improved/dim25-31-leech-recombinations/) match Ma’s 25D and Takhanov’s 26–31D lower bounds. The seven configurations differ from their inputs in the number of unpaired points. The 25D construction permits **77,239 independent height choices**. The 31D construction changes **62,030 directions** and raises our previous count by **3,210** to **255,152**. The verifier checks every pair and replays the bounds on the number of inequivalent configurations.

27 December 2026 — [A new fit of 18 short-body families in 42D](verifications/improved/dim42-eighteen-families/) gives **1,994,382 points** (+1,605). We move 43,575 neighbors and replace a family of 30 points with 2,937 new directions.

27 December 2026 — [Joint exchanges in 41D and 42D](verifications/improved/dim41-42-neighbor-exchanges/) give **1,460,160 points in 41D** (+57) and **1,992,777 in 42D** (+1,302). We insert short bodies and refit the neighboring directions together.

27 December 2026 — [Nine movable groups in 45D](verifications/improved/dim45-nine-movable-groups/) give **7,672,846 points** (+3,483). Jointly fitting 969,003 directions accommodates three new groups of 1,161 points each without any deletions.

27 December 2026 — [A larger exchange in 41D](verifications/improved/dim41-short-body-exchange/) gives **1,460,103 points** (+27). We fit 27 more short bodies and 72 neighbors together with the polar exchange.

27 December 2026 — [Coupled displacements in 43D](verifications/improved/dim43-coupled-displacements/) give **2,947,230 points** (+4,017). We jointly optimize 344,529 directions and replace 1,037 old points with ten families of 495 points each and 104 individual points.

27 December 2026 — [New sections in 43D and 45D](verifications/improved/dim43-45-rebuilt-sections/) give **2,943,213 in 43D** (+21,541) and **7,669,363 in 45D** (+484). The 43D construction has 103 families at squared body length 12. In 45D three groups of 133,272 directions move individually.

27 December 2026 — [Three new shells in a P48m section](verifications/improved/dim45-three-new-shells/) raise the 45D lower bound from 7,656,159 to **7,668,879**. Each shell adds 4,328 points. Replacing the earlier 264 individual additions gives a net gain of 12,720.

26 December 2026 — [Local exchanges and a larger rotation](verifications/improved/dim43-45-wider-exchanges/) give **2,921,672 in 43D**, **4,940,978 in 44D** and **7,656,159 in 45D**. The gains over the preceding constructions are 12, 9 and 16. The gains over the [26 December table](upper_bounds/cohn_20261226.json) are 45, 13 and 149.

26 December 2026 — [Coupled exchanges in four dimensions](verifications/improved/dim41-45-coupled-exchanges/) give **1,460,076 in 41D**, **2,921,660 in 43D**, **4,940,969 in 44D** and **7,656,143 in 45D**. The gains over the [26 December table](upper_bounds/cohn_20261226.json) are 2, 33, 4 and 133. The 45D construction moves 942 shared neighbors to admit 133 points.

26 December 2026 — [Signed support extensions](verifications/improved/dim34-38-signed-support-extensions/) give **404,284** in 34D, **456,468** in 35D, **601,108** in 37D and **695,800** in 38D. The gains over the preceding repository certificates are 4, 8, 1,472 and 10,156 points. Run `python run_all.py --sota --quick --only dim34-38-signed-support-extensions` for the four exact checks.

26 December 2026 — [An antipodal configuration in 32D](verifications/improved/dim32-antipodal-orbits/) gives **353,024 points** in **176,512 opposite pairs**. This adds 32 to the earlier repository count and matches [Kremer and Ma](README.md#results-and-construction-history). Run `python verifications/improved/dim32-antipodal-orbits/verify.py` with Python 3.10 or later and its standard library.

26 December 2026 — [Five blocks of eight coordinates](verifications/improved/dim39-40-five-block-orbits/) give **885,964 in 39D** and **1,270,640 in 40D**, gains of **44,984** and **58,240** over [Ma’s bounds in the 26 December table](upper_bounds/cohn_20261226.json). In 40D, 27 orbit representatives generate 4,765 full octads. Deleting one axis leaves 3,812 in 39D. Run `python verifications/improved/dim39-40-five-block-orbits/verify.py` with Python 3.10 or later and its standard library.

26 December 2026 — [A new 39D signed octad layer](verifications/improved/dim39-signed-octad-exchanges/) raises the lower bound to **841,748**, an increase of **768** over [Ma’s 840,980](upper_bounds/cohn_20261226.json). It exchanges 43 full supports for 22 others and increases the number of half supports from 666 to 720. The integer verifier uses only the Python standard library.

26 December 2026 — [New octad families in 35–37D](verifications/improved/dim35-37-octad-rebuild/) give **456,460**, **538,136** and **599,636** points. They exceed [Ma’s bounds](upper_bounds/cohn_20261226.json) by **116**, **640** and **5,196** respectively. The standalone integer replay checks every layer using Python 3.10+ and the standard library.

The [previous 38D certificate](verifications/improved/dim33-38-joint-sign-exchanges/) gives **685,644**, four above the 685,640 listed in [Cohn’s live table](https://cohn.mit.edu/kissing-numbers/) on the later check of 25 December. Run `python run_all.py --sota --quick --only dim33-38-joint-sign-exchanges` to replay the lower bounds. A [separate C++ check](research/signed-support-barriers-20261225/) establishes conditional limits on further changes in 32–40D.

25 December 2026 — [Joint changes to supports, signs and stars](verifications/improved/dim33-38-joint-sign-exchanges/) improve [S. Ma’s witnesses](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing#dimensions-covered-by-cohn) by **68 points in 33D, 64 in 34D and 132 in 38D**.

25 December 2026 — [Local exchanges and a relative rotation](verifications/improved/dim41-45-tilted-exchanges/) improve the [December 17 bounds](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-lower-bounds/december-17) by **4 in 41D, 15 in 43D, 1 in 44D and 5 in 45D**.

25 December 2026 — [A class of 16,462 signed P48p heads](verifications/improved/dim49-59-p48-reassignment/) improves all eleven of [Ma’s 49–59D bounds](common/llmcosolver_20261225.json) by 120 to 48,548 points. [Three layer changes in 89–96D](verifications/improved/dim89-96-heads-and-rows/PROOF.md) improve eight earlier repository bounds. The P48p verifier rechecks the full common class, the signed images and every tail family. The 89–96D verifier checks the changes and inherits old pair bounds. It requires a C++17 compiler.

As of 30 December 2026, `--sota` selects the **70** constructions that attain the
current lower bounds in the [results table](README.md#results-and-construction-history)
(18D, 25–46D, 49–71D and 73–96D). This includes 26–28D, where the project
matched Rustem Takhanov’s records. Verification covers both original records and matches.
All 70 registered counts remain in [RESULTS.md](RESULTS.md). The 31D three-octad certificate and the earlier 25–31D variants all reconstruct offline. An optional comparison reads the original public coordinate files to check how each variant differs.

From this repository's root:

```bash
python run_all.py --sota --quick          # short construction replays and registry audit
python run_all.py --sota --quick --changed # reuse passing checks only while their inputs match
python run_all.py --sota --list           # show the longer replays and coverage before running
python run_all.py --sota                  # also replay cosets, code enumeration and cap geometry
```

Before the 29–30D, 38–39D and norm-ten additions, the quick profile completed in about 3.5 minutes;
the unchanged-input `--changed` repeat completed in under 3 seconds. These are
local timings, and the long coset/code work is intentionally outside that short
profile.

The ordinary `run_all.py` modes remain available for historical constructions,
negative results and manuscript checks. `--sota` selects the current construction
packages; it always uses the audit's `--repository-only` mode. `--quick` selects
the short replays without weakening their angle checks. The per-dimension report
states which checks were deferred. `--changed` means reuse of a local passing run,
not a new mathematical verification. All commands require assertions enabled.

| Dimensions | Available verification | Remaining inputs or longer work |
|---|---|---|
| 18 | Reconstruct all 8,358 points and check every pair exactly | None beyond the stated mathematical construction |
| 25 | Reconstruct the 197,601 directions and check every pair with integer bounds | Python 3.10+ and NumPy. Independent C++17 replay with GMP |
| 27–28 | Complete integer coordinates, all unordered point pairs and direct-int64 inserted-point checks | NumPy |
| 29 | Rebuild the 13-dimensional section, check all pairs and distinguish the indexed variants up to orthogonal transformations | Python 3.10+ and NumPy. Optional C++17 coordinate replay |
| 30 | Rebuild three sets of sign choices, verify the exchange and check every pair using antipodal symmetry | Python 3.10+ and NumPy. Optional C++17 coordinate replay |
| 31 | Recompute signed cycles on each heavy line and verify all product pairs in the E7 section. The last coefficient has weight 2 | Python 3.10+ and NumPy. Optional C++17 coordinate replay |
| 40 | Self-contained exact QR enumeration, octad/support and signed-star checks, root ledger, and radical daughter angles | Python 3, NumPy 2.0+ |
| 26 | 27D section, exact rational kernel, and every unordered exterior pair with `--full` | NumPy |
| 32 | Rebuild the frame, 531 extra words and the split triangles. Remove eight points from a single edge and check all product pairs. [Compare with the earlier code](verifications/improved/dim32-e8-trimmed-triangle/) using `--compare` | Python 3.10+ and NumPy. Optional C++17 coordinate replay |
| 38–39 | Check centered QR48 layers and the 39D double circulant, including projection distances, the real-tail bound and the 552 contacts per new point | Python 3.10+. Optional C++20 coordinate replay |
| 33 | Reconstruct the joint exchanges of four-root words and tail triples and verify all product distances | Python 3.10+ and NumPy. Optional C++17 coordinate replay |
| 34–35 | Refill the signed cycles and check all products, including the longer tails in 34D and six tail lines in 35D | Python 3.10+ and NumPy. Optional C++17 coordinate replay |
| 36 | Replay the line exchange and check every lift and product pair | Python 3.10+ and NumPy. Optional C++20 pair and conditional maximum checks |
| 37 | Check all 35 dense groups in ℤ[√2], 2,570 full octads, three half octads and the star/root exchange | Python 3.10+. Optional NumPy export and C++20 pair check. OR-Tools is used only in the extended conditional maximum proof |
| 36–37 (earlier construction) | Fresh exact source replay and independent reconstruction of all retained base switches; every added/retained phase and latitude interaction, plus malformed-proof controls | Python 3.9+, NumPy and SymPy; no unverified parent population |
| 41 | Transfer 150 family cutoffs and verify the replacement of 2,923 directions by 3,031 rays | 42D affine section |
| 43 | Verify the exchange of 1,037 for 5,054 points, then check 344,529 normalized displacements and all remaining close pairs exactly | Shell counts and separation of the 438 parent families from `dim43-45-rebuilt-sections/verify43.py` |
| 42 | Check the replacement of 44,851 points by 47,795 rays, including products with the six pure heads | 42D affine section |
| 44 | Exact Cayley transform, residual pairs after displacement bounds and 17 rays against every family | Parent minimum, moment counts and family angles |
| 45 | 70 shells in 19 groups, exact angular bounds for 969,003 movable directions and direct tests of all remaining close pairs | Earlier 45D geometry and calibrated shell counts |
| 46 | Exact head ranks and angles | Complete-family population identities and tables are inherited; the latest large shells have not all been freshly enumerated |
| 49–58 | Replay all eleven P48p dimensions including historical 59D. Check 971 classes, all 15,832,582 signed assignments, every tail and all exceptional families. Use `verify.py --expanded` for direct within-class checks. | Python and NumPy. Inherited P48p Gram identification, minimum and shell size |
| 59–68 | [Binary support and sign exchanges](verifications/improved/dim59-68-sign-exchanges/) with every support intersection, affine sign counts, the 12-site extension and fixed-check bounds | Python 3.10+, SymPy, C++17 and the binary projection inputs |
| 69 | Two independent exact D7 population and D4 geometry proofs; complete 162,969-profile domain, rational duals, integer ceiling and two 69D poles | Published Gamma72 minimum, shell population and spherical 11-design; no ambient shell enumeration |
| 70–71 | Exact moment/LP certificates and exhibited section Grams | Published Gamma72 minimum and design theorem |
| 73 | Completed lattice certificate, int64 cap surgery, 7663 norm-ten heads in two exact arithmetics and non-lattice witness (`verify73.py`) | Published Gamma72 parent facts; `verify73.py --rebuild` regenerates the block enumerations |
| 77–84 | [Extra signed Γ72 triples](verifications/improved/dim77-84-gamma72-extra-triples/) with exact new-to-old and new-to-new products, including the replacement 500-point tail code in 82D | Same published lattice facts as in 85D. The checker uses C++17 and OpenMP |
| 85 | [Rebuilt Γ72 layers](verifications/improved/dim77-85-gamma72-rebuilt/) with exact signed products, all additional offsets, all three horizontal profiles and extra tails | Published Γ72 minimum and shell count, and Leech lattice facts as in the 73–82D parent |
| 74–76 | Nearest-subset checks, integral isometries, tail ranks and all retained cross-head inequalities | Deferred in quick mode; about an hour for the full replay. The 21 completed block lists and completion metadata are inputs; the original enumerations are not rerun |
| 86–88 | [Ternary phases from Meadows codes](verifications/improved/dim86-90-ternary-phases/) with all phase distances and changed contributions | Inherited marked Pless geometries and outer counts, Python 3.10+ and C++17 |
| 89, 91–93 | [Punctured axes and Julin signs](verifications/improved/dim89-93-julin-projections/) with all Golay patterns | Python 3.10+ and inherited parent geometry |
| 90 | [Ternary phases from Meadows codes](verifications/improved/dim86-90-ternary-phases/) with the shortened QR48 core, small layers and surviving QR16 words | Python 3.10+ and C++17 |
| 94 | [All 72 E6 heads](verifications/improved/dim94-e6-transversal/) with the Z8 minimum, head products, shifted modes and sparse transfer | Earlier sparse pairs are inherited. Python 3.10+, NumPy and threadpoolctl |
| 95–96 | [Signed dodecacode](verifications/improved/dim94-96-dodecacode-parity/) with all sign projections and changed row interfaces | Python 3.10+ and the unchanged part of the six-row construction |

The SOTA profile is validated against both README.md and RESULTS.md. A new SOTA
dimension or changed package without a matching verification route causes an
error. PASS means the named replay succeeded within its documented scope;
DEFERRED and GAP do not mean verified. Failure or reuse of an audit or shared
cap-algebra check also affects the dependent coverage rows.

## Fast certificates and stronger bounds in 87–94D

On 25 October 2026, the local CPU continuation increased the seed from
2,454 to 2,465 lines and selected its images by maximum marginal coverage.
The shipped 24.4 MB certificate contains that seed, 16,632 explicit integral
isometries and survivor masks, specifying 34,857,986 distinct retained lines.
It improves the registered cap bounds throughout 87–94D. From the cap package:

```bash
python scripts/verify_symmetry.py
python scripts/verify_symmetry.py --complete
```

The first command passed in 6.64 seconds on local CPU. It checks every seed
angle once, then proves every matrix preserves the Gram. Exact factored hashes
and a global sort establish disjointness without materialising every image.
Equal or antipodal vectors always have equal keys, so hash collisions cause
rejection rather than a false PASS. Integer partial-sum bounds justify every
binary32 and binary64 multiplication. The full seed check uses int64.

The second command checks every auxiliary inequality as well. Large pole
products use a rigorous coarse bound, followed by exact Python-integer checks
for every undecided pair. Exact span checks use a small basis and its
annihilator. These shortcuts preserve the original geometric conditions.
The quick SOTA profile runs this complete command and no longer reports a
GPU-family GAP for these eight dimensions.

The older 32,000-class greedy family remains construction history. Its
`scripts/gpu/check_cert.py` checks a run receipt and statistics, not every
angle. Rebuilding that entire discovery run is unnecessary for the stronger
registered bounds: their complete coordinates are specified by the new
certificate, and the checker uses only NumPy, SciPy/SymPy for the auxiliary
checks, and the shipped files. The published Gamma72 minimum and shell size
remain parent inputs.

## Where the long coset replay spends time

The installed 88D report records 11,640 independent product families,
1,059,240 coset pairs and 105,000,212,525 representative products. Its completed
replay took about 34 minutes on the source machine. The package's full replay
also checks the 4-seed and 8-seed constructions and their common nearestness
inputs. These are coordinate products, not a reconstruction of the discovery
search. The verifier already uses isometries to reuse product families and
proves an absolute-term bound before using exact binary32 arithmetic.

Checking the displayed counts in `final.py` is fast, but does not replace these
geometric checks. For repeated local review, `--changed` avoids repeating a
successful replay when the measured inputs and environment are unchanged.

## Retained mixed-pair support continuation in 95--96D

The code-layer package checks all 338,559,231 pairs of its 26,022 physical
supports. `python verifications/improved/dim61-68-95-96-code-layers/verify95_96.py`
replays the coordinate and packed-integer certificates, sign distances,
95D section counts and GF(4) dual trace obstructions. The latter certify
2,073 supports that occupy thirteen or fourteen rows. Both fresh receipts
must match the pinned files. The retained predecessor bounds are 13,313,343,680 in 96D
(+22,560,768) and 7,101,541,132 in 95D (+9,209,856) over the preceding
repository certificate. The default package verifier includes both replays.

## Norm-ten continuation in 73D and 77--79D

`python verifications/improved/dim73-88-gamma72-cosets/verify_norm10.py`
checks the explicit 73D addition and the exact whole-shell existence bounds
in 77--79D. The latter derive the theta coefficients and design moments,
check all finite tail products, and evaluate the weighted-priority refinement
of Caro--Wei over rational numbers. Mixed shells give 760 tails in 77D and
2232 in 78D; 79D reweights its existing 4158 tails. The fast command
`python verifications/improved/dim73-88-gamma72-cosets/verify_weighted_norm10.py`
replays the new certificates alone, including all 22,848,388 ordered products.
They do not enumerate the selected full-shell head sets. The 73D parent
certificates are replayed as part of this command.


## Further 28 October 73–96D certificates

`verify_norm10.py` in the Gamma72 coset package now checks the 7,663-head
explicit 73D layer in int64 and provably exact binary32 (120,048,558
products per representation), and the signed-orbit existence proofs in
82–85D and 87D. `signed_norm10_certificate.py` derives complete orbit
profiles combinatorially; `verify_signed_profiles.py` re-derives them from
polynomial coefficients and checks all pure-root products and ranks.
The latter proofs retain the published Gamma72/all-shell design inputs
and do not enumerate selected norm-ten heads.

`verify95_96.py` checks the new 24,645-support family: all 303,675,690
support pairs in physical coordinates and again in packed integer form,
plus the exact sign and section counts.

## Nonlinear Golay parent and sections in 88–96D

`python verifications/improved/dim88-96-z8-golay/verify.py` checks both exact
compressed-construction proofs and malformed-certificate controls. Each proof
checks all 16,777,216 Z4 words, 4,166,151 octad-coset exclusions and 338,559,231
support pairs. It derives every dense projection and sparse section count.
The (96,2^37,24) parent is published work of Duursma–Greferath–Litsyn–Schmidt
(2001), previously missed by the linear-code comparison. The 92–96D floors
now use that code and its shortenings; the standard full-chain evaluation is
recorded separately as a derived comparison. No 2^37-word enumeration is claimed.
Both the SOTA profile and CI run this complete package replay.

**17 November 2026: twelve punctured Z8 fibers.** **12,884,901,888 in 88D**, +3,294,110,112 (+34.34659%) over the preceding repository bound. The same bound improves 89D by zero-coordinate embedding. [Complete exact parent, population, pair-type and injectivity proof](verifications/improved/dim88-89-z8-prefix-anticode/); no exhaustive worldwide-priority claim.

Run `python verifications/improved/dim88-89-z8-prefix-anticode/verify.py`.

**17 November 2026: mixed-latitude Z8 fibers in 89D.** **13,958,643,714**, +1,073,741,826 (about +8.33333%) over the twelve-fiber embedding. Thirteen fibers with two opposite nonzero heights plus two pure poles, exact pointwise normalization and full inherited parent replay. [Independent complete proof](verifications/improved/dim88-89-z8-prefix-anticode/mixed89/AUDIT.md); no exhaustive worldwide-priority claim.

