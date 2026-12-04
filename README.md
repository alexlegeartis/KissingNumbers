# Kissing numbers: constructions and verification in dimensions 18 through 96

[Henry Cohn’s kissing-number table](https://cohn.mit.edu/kissing-numbers/) was **checked 28 November 2026 (Moscow time)**. It credits this repository in **19 dimensions**: 18, 25, 28, 30–32 and 34–46. [Dated 48-row comparison and attribution](common/cohn_20261128.json).

**Current comparisons.** [Takhanov](https://github.com/k-nic/KissingNumbers) leads in **26D** (201,212 vs. our 201,204) and **27D** (210,108 vs. 209,884). **40D is reclaimed:** [1,140,183 by a joint octad–star rebuild](verifications/improved/dim40-joint-octad-star-rebuild/), 1,008 above [P. Carder’s 1,139,175](https://doi.org/10.5281/zenodo.24619144). **33D improves to [370,590](verifications/improved/dim33-recentered-dense-split/)**, two above Carder’s 370,588. **34D improves to [391,010](verifications/improved/dim34-dense-pair-split/)**, two above Carder’s 391,008. **35D improves to [415,372](verifications/improved/dim35-dense-pair-splits/)**, four above Carder’s 415,368. **38D is reclaimed:** [662,552 by joint octad and star replacement](verifications/improved/dim38-carder-three-swaps-662552/), 28 above the 662,524 Cohn attributes to Carder's octads and our dense construction. **39D now has [834,460](verifications/improved/dim39-binary-orthoplex-cosets-834460/)**, up **50,976** from the previous 783,484 in Cohn’s table. **29D is reclaimed:** our 232,248 is 18 above Takhanov’s 232,230 in the dated Cohn comparison. **36D** remains at our listed 506,628. The Carder comparisons were checked against [Cohn’s table](https://cohn.mit.edu/kissing-numbers/) on 4 December 2026.

Verified construction lower bounds in **70 dimensions**, with exact proof packages and retained research history. A kissing configuration consists of unit vectors whose pairwise inner products are at most 1/2.

> [!IMPORTANT]
> These are lower bounds, not proofs of optimality. Each verification package identifies its exact checks and inherited lattice, population or design premises; some large constructions are existence proofs rather than complete coordinate lists. Comparisons are limited to the named, dated sources, not a worldwide-priority guarantee. The [manuscript update remains deferred](RESEARCH_GUIDE.md#the-write-up).

[Weekly history](#recent-updates) · [Construction and verification guide](RESEARCH_GUIDE.md) · [Replay coverage](SOTA_VERIFY.md) · [Sphere-packing companion](https://github.com/alexlegeartis/SpherePackings)

The twelve-fiber continuation gives **12,884,901,888 in 88D** (+34.34659% over the preceding repository result), also valid in 89D by embedding. Mixed latitudes then raise 89D to **13,958,643,714** (about +8.33333% over that embedding).

[Re-marked axial Pless and Steiner squares](verifications/improved/dim86-87-remarked-square/) yield **8,008,545,838 in 86D** and **8,160,981,972 in 87D**. A [two-coordinate shortening in 88D](verifications/improved/dim88-axial-pless/) gives **13,357,769,652** (+2.52%).

Two asymmetric latitude pairs and [353 new Golay support patterns](verifications/improved/dim88-89-golay-variable-punctures/) raise **89D to 15,177,390,082** (+1,125,793,792 over the prior repository construction). The same new patterns also improve **88D to 13,029,906,432**.

Larger [shifted dodecacode lists](verifications/improved/dim92-96-shifted-dodecacode-outer-extension/) and [BCH and complementary parity flat layers](verifications/improved/dim94-96-hexary-parity-packing/) are retained in the [adapted dodecad sign kernels](verifications/improved/dim96-adapted-dodecad-fibres/), and the [mixed-tetrad axis and sign fibres](verifications/improved/dim96-mixed-tetrad-axis-sign-fibres/) and [row-alphabet repacking](verifications/improved/dim96-mixed-tetrad-row-alphabet-repack/) gave the preceding **209,299,907,072 in 96D**. The separate [108-head E7 construction](verifications/improved/dim95-e7-108-heads/) with [coordinate-aligned dodecad fibres](verifications/improved/dim94-95-coordinate-aligned-dodecad-fibres/) and [mixed-tetrad fibres](verifications/improved/dim94-95-mixed-tetrad-axis-sign-fibres/) gave the preceding **117,097,130,108 in 95D**.

A concentrated six-coordinate signed layer raises the exact project lower bounds to **74,147,571,308 in 94D** and **117,097,244,644 in 95D** (both +114,536; [proof and replay](verifications/improved/dim94-95-concentrated-six-coordinate-supports/)), and **209,300,845,920 in 96D** (+938,848; [proof and replay](verifications/improved/dim96-concentrated-six-coordinate-supports/)). These are relative gains of approximately 0.0001545%, 0.0000978%, and 0.0004486%, respectively.

Individually normalized Z8 fibers and the [enlarged flat layer](verifications/improved/dim91-93-flat-parity-extensions/) reach **25,917,421,568 in 91D**, **34,507,356,160 in 92D**, and **47,392,258,048 in 93D**.

The [shortening and larger pattern lists](verifications/improved/dim88-95-golay-shortening/) extend the Golay–dodecacode method to **88D and 89D**, and further strengthen **92–95D**.

## Results and construction history

**Recorded comparison** is the historical, attributed baseline, not necessarily the latest competing result. **Source years** date the cited results or the ingredients of a derived bound, not a standalone publication of the derived total. Earlier dates are retained when a later linked revision contains the same value. **Gain** is measured against that baseline; later improvements and supersessions are kept in the [comparison history](HISTORY.md#record-status-and-retained-results). **SOTA** means best in the reviewed sources, not proven optimal. Cohn’s live table was checked on 28 November 2026 (Moscow time); its 1–48D coverage does not establish the status of higher-dimensional results, which use the separately named sources. [Full column definitions and comparison scope](RESEARCH_GUIDE.md#reading-the-results-table).

| dim | recorded comparison | comparison method / source | **this work** | SOTA value | gain over recorded comparison | later gain | SOTA period | our method | superseding method |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 18 | 7 654 | [Cohn–Li (2024; v3 2026), BW16 + hexagons](https://arxiv.org/abs/2411.04916v3) | **8 358** | **SOTA** | +9.2% | — | since 2026-09-17 | [BW16](verifications/improved/dim18-bent-hexagon/) | — |
| 25 | 197 056 | [Ma et al., PackingStar (2025; v4 2026)](https://arxiv.org/abs/2511.13391v4) | **197 586** | **SOTA** | +0.269% | — |2026-08-30 to 2026-09-28; since 2026-10-26 | [Critical-cluster replacement and exact contacts](verifications/improved/dim25-critical-cluster/) | — |
| 26 | 199 868 | [Takhanov–Yun, deformed caps + free heads (2026)](https://github.com/k-nic/kissing_d25-31/blob/b3768310ba566da5c8947546266c103fbcdce181/paper.pdf) | **201 204** | 201 212 | +0.66844% | +0.00398% | superseded 2026-11-25 | [27D section and rational kernel](verifications/improved/dim26-section-rational-kernel/) | [Takhanov (2026), v0.2: four replacement codes](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2) |
| 27 | 201 589 | [Takhanov–Yun, cap colouring (2026)](https://github.com/k-nic/kissing_d25-31/blob/b3768310ba566da5c8947546266c103fbcdce181/paper.pdf) | **209 884** | 210 108 | +4.1148% | +0.10673% | superseded 2026-11-17 | [E8 head-frame replacement](verifications/improved/dim26-27-radical-orbits/) | [Takhanov’s Leech midpoint construction (2026)](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1) |
| 28 | 205 172 | [K. Li, Leech lift and auxiliary layers (2026)](https://github.com/Felpix-Studios/kissing-number/blob/b823640f4e98134b9d55b27288132ee954a8affa/preprints/leech-lift-d28-d31/paper.pdf) | **223 528** | **SOTA** | +8.94664% | — | updated 2026-11-18 | [E8 root and auxiliary exchange](verifications/improved/dim28-takhanov-root-exchange/) | — |
| 29 | 209 496 | [Ma et al., PackingStar (2025; v4 2026)](https://arxiv.org/abs/2511.13391v4) | **232 248** | **SOTA** | +10.86035% | — | reclaimed 2026-11-27; updated 2026-11-29 | [Coupled three-colour tail restoration](verifications/improved/dim29-three-colour-restore/) | — |
| 30 | 220 440 | [Ma et al., PackingStar (2025; v5 2026)](https://arxiv.org/abs/2511.13391v5) | **248 506** | **SOTA** | +12.73181% | — | updated 2026-11-22 | [Lifted Leech contact midpoints](verifications/improved/dim30-row-midpoint-packing/) | — |
| 31 | 238 350 | [Ma et al., PackingStar (2026; v5)](https://arxiv.org/abs/2511.13391v5) | **251 524** | **SOTA** | +5.52717% | — | updated 2026-11-18 | [Joint midpoint exchange](verifications/improved/dim30-31-midpoint-exchanges/) | — |
| 32 | 352 320 | [Lin, support code + ERS layers (2026)](https://github.com/QH-Lin/kissing-number-32/tree/f367a9c5a051c0d6821ce71324b9dfa1ead76c2e) | **352 992** | **SOTA** | +0.190736% | — | since 2026-11-07 | [Non-antipodal signed octad continuation](verifications/improved/dim32-35-signed-layers/nonantipodal32/) | [Comparison scope](verifications/improved/dim32-35-signed-layers/nonantipodal32/evidence/public_comparison.json) |
| 33 | 370 240 | [Lin, support code + ERS layers (2026)](https://github.com/QH-Lin/kissing-numbers-33-39/tree/0c4e2bd486061b3fd55e128ac3497bfb12b73f07) | **370 590** | **SOTA** | +0.094533% | — | updated 2026-12-04 | [Recentered dense pair split](verifications/improved/dim33-recentered-dense-split/) | Previous verified: [P. Carder](https://doi.org/10.5281/zenodo.24707886), 370 588 |
| 34 | 390 980 | [Lin, support code + ERS layers (2026)](https://github.com/QH-Lin/kissing-numbers-33-39/tree/0c4e2bd486061b3fd55e128ac3497bfb12b73f07) | **391 010** | **SOTA** | +0.007673% | — | updated 2026-12-04 | [Dense antipodal-pair split](verifications/improved/dim34-dense-pair-split/) | Previous verified: [P. Carder](https://doi.org/10.5281/zenodo.24619144), 391 008 |
| 35 | 415 308 | [Lin, support code + ERS layers (2026)](https://github.com/QH-Lin/kissing-numbers-33-39/tree/0c4e2bd486061b3fd55e128ac3497bfb12b73f07) | **415 372** | **SOTA** | +0.015410% | — | updated 2026-12-04 | [Dense antipodal-pair splits](verifications/improved/dim35-dense-pair-splits/) | Previous verified: [P. Carder](https://doi.org/10.5281/zenodo.24707886), 415 368 |
| 36 | 484 760 | [Yang et al., signed replacements (2026)](https://arxiv.org/abs/2609.35051v1) | **506 628** | **SOTA** | +4.511098% | — | updated 2026-11-23 | [Coxeter–Todd cell perturbations and recovery](verifications/improved/dim36-ct-neutral-reheat/) | — |
| 37 | 500 008 | [Olivier, using Lin's code (2026)](https://doi.org/10.5281/zenodo.23569153) | **544 666** | **SOTA** | +8.9315% | — | updated 2026-11-22 | [QR 12-flat phase repacking](verifications/improved/dim37-qr-flat-repack/) | — |
| 38 | 605 322 | [Qihong Lin, Leech equatorial augmentation (2026)](https://arxiv.org/abs/2611.03682) | **662 552** | **SOTA** | +9.454472% | — | reclaimed 2026-12-04 | [Joint octad and star replacement](verifications/improved/dim38-carder-three-swaps-662552/) | Previous verified: [Cohn's table](https://cohn.mit.edu/kissing-numbers/), 662 524, Carder octads plus our square lift |
| 39 | 755 988 | [Edel–Rains–Sloane (1998 method)](https://arxiv.org/abs/math/0207291) + [Brouwer’s archived 39D bound](https://aeb.win.tue.nl/codes/Andw.html-old5#kiss) | **834 460** | **SOTA** | +10.38006% | — | updated 2026-11-29 | [Orthoplex of affine binary cosets](verifications/improved/dim39-binary-orthoplex-cosets-834460/) | — |
| 40 | 1 092 000 | [Dorofeev–Sun–Wang, P48 sections (2026)](https://arxiv.org/html/2607.20359v4) | **1 140 183** | **SOTA** | +4.41236% | — | reclaimed 2026-12-04 | [Joint octad–star rebuild](verifications/improved/dim40-joint-octad-star-rebuild/) | Previous comparator: [P. Carder, 2026 release](https://doi.org/10.5281/zenodo.24619144), 1 139 175 |
| 41 | 1 324 472 | [Dorofeev–Sun–Wang, P48 sections (2026)](https://arxiv.org/abs/2607.20359v4) | **1 460 066** | **SOTA** | +10% | — | updated 2026-11-22 | [Affine shell replay](verifications/improved/dim41-43-affine-sections/) | — |
| 42 | 1 792 386 | [Dorofeev–Sun–Wang, P48 sections (2026)](https://arxiv.org/abs/2607.20359v4) | **1 991 475** | **SOTA** | +11% | — | updated 2026-11-22 | [Affine shell replay](verifications/improved/dim41-43-affine-sections/) | — |
| 43 | 2 553 792 | [Yang et al., P48n section (2026)](https://arxiv.org/abs/2609.35051v1) | **2 921 074** | **SOTA** | +14% | — | updated 2026-11-29 | [Exact affine extension](verifications/improved/dim43-affine-pure-extension/) | — |
| 44 | 4 153 600 | [Conway–Sloane P48 sections (1982)](https://doi.org/10.2307/2007025); [counts: Dorofeev–Sun–Wang (2026)](https://arxiv.org/abs/2607.20359v4) | **4 940 961** | **SOTA** | +19% | — | updated 2026-11-22 | [Scaled D4 section](verifications/improved/dim44-d4-section/) | — |
| 45 | 7 380 090 | [Yang et al., QR neighbour projection (2026)](https://arxiv.org/abs/2609.35051v1) | **7 655 249** | **SOTA** | +3.7% | — | 2026-11-26 | [P48n D4 projection and heads](verifications/improved/dim45-p48n-d4-heads/) | — |
| 46 | 12 309 600 | [Conway–Sloane P48 sections (1982)](https://doi.org/10.2307/2007025); [counts: Dorofeev–Sun–Wang (2026)](https://arxiv.org/abs/2607.20359v4) | **13 387 797** | **SOTA** | +8.8% | — | since 2026-10-23 | [P48n heads](verifications/improved/dim41-46-p48-heads/) | — |
| 49 | 52 416 002 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [1D tail](common/published.py) *(derived)* | **52 431 658** | **SOTA** | +0.0299% | — | updated 2026-11-22 | [Joint signed exchange](verifications/improved/dim49-joint-signed-exchange/) | — |
| 50 | 52 416 006 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [2D tail](common/published.py) *(derived)* | **52 462 983** | **SOTA** | +0.0896% | — | updated 2026-11-22 | [Global owner refill and tail palettes](verifications/improved/dim50-60-p48-global-owner-refill/) | — |
| 51 | 52 416 012 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [3D tail](common/published.py) *(derived)* | **52 509 956** | **SOTA** | +0.1792% | — | updated 2026-11-22 | [Global owner refill and tail palettes](verifications/improved/dim50-60-p48-global-owner-refill/) | — |
| 52 | 52 416 024 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [4D tail](common/published.py) *(derived)* | **52 603 839** | **SOTA** | +0.3583% | — | updated 2026-11-22 | [Global owner refill and tail palettes](verifications/improved/dim50-60-p48-global-owner-refill/) | — |
| 53 | 52 416 040 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [5D tail](common/published.py) *(derived)* | **52 728 778** | **SOTA** | +0.5966% | — | updated 2026-11-22 | [Global owner refill and tail palettes](verifications/improved/dim50-60-p48-global-owner-refill/) | — |
| 54 | 52 416 072 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [6D tail](common/published.py) *(derived)* | **52 978 100** | **SOTA** | +1.0722% | — | updated 2026-11-22 | [Global owner refill and tail palettes](verifications/improved/dim50-60-p48-global-owner-refill/) | — |
| 55 | 52 416 126 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [7D tail](common/published.py) *(derived)* | **53 396 038** | **SOTA** | +1.8695% | — | updated 2026-11-22 | [Global owner refill and tail palettes](verifications/improved/dim50-60-p48-global-owner-refill/) | — |
| 56 | 52 416 240 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [8D tail](common/published.py) *(derived)* | **54 267 873** | **SOTA** | +3.5326% | — | updated 2026-11-22 | [Global owner refill and tail palettes](verifications/improved/dim50-60-p48-global-owner-refill/) | — |
| 57 | 52 416 306 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [9D tail: Leech–Sloane 1971](https://doi.org/10.4153/CJM-1971-081-3) *(derived)* | **54 766 981** | **SOTA** | +4.4846% | — | updated 2026-11-22 | [Global owner refill and tail palettes](verifications/improved/dim50-60-p48-global-owner-refill/) | — |
| 58 | 52 416 510 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [10D tail: Ganzhinov 2022](https://arxiv.org/abs/2207.08266) *(derived)* | **56 281 695** | **SOTA** | +7.3740% | — | updated 2026-11-22 | [Global owner refill and tail palettes](verifications/improved/dim50-60-p48-global-owner-refill/) | — |
| 59 | 52 416 604 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [11D tail: Bianchi et al. 2026](https://arxiv.org/abs/2606.10402) *(derived)* | **56 969 166** | **SOTA** | +8.6853% | — | updated 2026-11-23 | [Eight-for-six pure-tail exchange](verifications/improved/dim59-p48-signed103/) | — |
| 60 | 52 416 841 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [12D tail: Takhanov et al. 2026](https://arxiv.org/abs/2606.18984) *(derived)* | **86 423 592** | **SOTA** | +64.877529% | — | updated 2026-11-28 | [Joint parity rephasing on the D4 fold](verifications/improved/dim60-joint-parity-banks/) | — |
| 61 | 52 417 154 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [13D tail: Zinoviev–Ericson 1999](https://www.mathnet.ru/eng/ppi457) *(derived)* | **122 604 210** | **SOTA** | +133.900929% | — | updated 2026-11-28 | [Joint Hamming-bank transfer](verifications/improved/dim61-joint-hamming-transfer/) | — |
| 62 | 52 417 932 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [14D tail: Ganzhinov 2022](https://arxiv.org/abs/2207.08266) *(derived)* | **173 733 268** | **SOTA** | +231.438615% | — | updated 2026-11-23 | [Four spike prefixes with a Kerdock subcode](verifications/improved/dim62-dg-fourth-kerdock/) | — |
| 63 | 52 418 564 | [Leech–Sloane P48 (1971)](https://doi.org/10.4153/CJM-1971-081-3) ⊕ [15D tail: Leech–Sloane 1971](https://doi.org/10.4153/CJM-1971-081-3) *(derived)* | **234 222 852** | **SOTA** | +346.831874% | — | updated 2026-11-27 | [Doubled spike quotient](verifications/improved/dim63-doubled-spike-quotient/) | — |
| 64 | 331 737 984 | [Edel-Rains-Sloane (1998)](https://arxiv.org/abs/math/0207291) | **423 994 112** | **SOTA** | +27.809938% | — | updated 2026-11-29 | [Rank-32 outer support extension](verifications/improved/dim64-rank32-outer-banks/) | — |
| 65 | 331 737 986 | [ERS64 (1998)](https://arxiv.org/abs/math/0207291) plus two poles *(derived)* | **429 784 834** | **SOTA** | +29.555508% | — | updated 2026-11-29 | [Certified diagonal hybrid of weight-14 banks](verifications/improved/dim65-66-tag3-hybrid/) | — |
| 66 | 331 737 990 | [Edel–Rains–Sloane 64D (1998)](https://arxiv.org/abs/math/0207291) ⊕ A2 *(derived)* | **437 862 150** | **SOTA** | +31.990355% | — | updated 2026-11-29 | [Certified diagonal hybrid of weight-14 banks](verifications/improved/dim65-66-tag3-hybrid/) | — |
| 67 | 331 737 996 | [Edel–Rains–Sloane 64D (1998)](https://arxiv.org/abs/math/0207291) ⊕ A3 *(derived)* | **454 420 744** | **SOTA** | +36.981820% | — | updated 2026-12-03 | [Atlas row replacements](verifications/improved/dim67-68-multi-atlas-replacement/) | — |
| 68 | 331 737 984 | [Edel–Rains–Sloane 64D (1998)](https://arxiv.org/abs/math/0207291), embedded *(derived)* | **486 115 098** | **SOTA** | +46.535857% | — | updated 2026-12-03 | [Atlas row replacements](verifications/improved/dim67-68-multi-atlas-replacement/) | — |
| 69 | 331 737 984 | [Edel–Rains–Sloane 64D (1998)](https://arxiv.org/abs/math/0207291), embedded *(derived)* | **780 388 888** | **SOTA** | +135.242549% | — | updated 2026-11-17 | [Exact Gamma72 D4 fiber rescaling](verifications/improved/dim68-91-lattice-code-continuation/) | — |
| 70 | 331 737 984 | [Edel–Rains–Sloane 64D (1998)](https://arxiv.org/abs/math/0207291), embedded *(derived)* | **1 361 151 808** | **SOTA** | 4.10x | — | updated 2026-11-22 | [Mixed Γ72 A2 normal embedding](verifications/improved/dim70-gamma72-mixed-a2-normals/) | — |
| 71 | 331 737 984 | [Edel–Rains–Sloane 64D (1998)](https://arxiv.org/abs/math/0207291), embedded *(derived)* | **2 623 656 288** | **SOTA** | +690.882086% | — | updated 2026-11-22 | [Single-block Γ72 refill](verifications/improved/dim71-gamma72-single-block-refill/) | — |
| 73 | 6 218 175 602 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [1D tail](common/published.py) *(derived)* | **6 218 449 010** | **SOTA** | +0.004396% | — | updated 2026-11-22 | [Depth-six Γ72 lattice shell](verifications/improved/dim73-82-gamma72-depth6-lattice/) | — |
| 74 | 6 218 175 606 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [2D tail](common/published.py) *(derived)* | **6 218 995 830** | **SOTA** | +0.013190% | — | updated 2026-11-22 | [Depth-six Γ72 lattice shell](verifications/improved/dim73-82-gamma72-depth6-lattice/) | — |
| 75 | 6 218 175 612 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [3D tail](common/published.py) *(derived)* | **6 219 816 924** | **SOTA** | +0.026395% | — | updated 2026-11-22 | [Depth-six Γ72 lattice shell](verifications/improved/dim73-82-gamma72-depth6-lattice/) | — |
| 76 | 6 218 175 624 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [4D tail](common/published.py) *(derived)* | **6 221 459 976** | **SOTA** | +0.052818% | — | updated 2026-11-22 | [Depth-six Γ72 lattice shell](verifications/improved/dim73-82-gamma72-depth6-lattice/) | — |
| 77 | 6 218 175 640 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [5D tail](common/published.py) *(derived)* | **6 223 377 992** | **SOTA** | +0.083664% | — | updated 2026-11-23 | [Half-sign tails and coupled Γ72 profiles](verifications/improved/dim81-85-gamma72-half-sign/) | — |
| 78 | 6 218 175 672 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [6D tail](common/published.py) *(derived)* | **6 227 143 800** | **SOTA** | +0.144224% | — | updated 2026-11-23 | [Half-sign tails and coupled Γ72 profiles](verifications/improved/dim81-85-gamma72-half-sign/) | — |
| 79 | 6 218 175 726 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [7D tail](common/published.py) *(derived)* | **6 233 438 398** | **SOTA** | +0.245453% | — | updated 2026-11-23 | [Half-sign tails and coupled Γ72 profiles](verifications/improved/dim81-85-gamma72-half-sign/) | — |
| 80 | 6 218 175 840 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ E8 (tabulated direct sum) | **6 246 118 720** | **SOTA** | +0.449374% | — | updated 2026-11-23 | [Half-sign tails and coupled Γ72 profiles](verifications/improved/dim81-85-gamma72-half-sign/) | — |
| 81 | 6 218 175 906 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [9D tail: Leech–Sloane 1971](https://doi.org/10.4153/CJM-1971-081-3) *(derived)* | **6 251 562 978** | **SOTA** | +0.536927% | — | updated 2026-11-23 | [D9 roots and even-octad tail layer](verifications/improved/dim81-gamma72-d9-octad/) | — |
| 82 | 6 218 176 110 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [10D tail: Ganzhinov 2022](https://arxiv.org/abs/2207.08266) *(derived)* | **6 269 102 538** | **SOTA** | +0.818993% | — | updated 2026-11-23 | [D5 and weighted norm-four tail layer](verifications/improved/dim82-83-gamma72-norm4-tail-weave/) | — |
| 83 | 6 218 176 204 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [11D tail: Bianchi et al. 2026](https://arxiv.org/abs/2606.10402) *(derived)* | **6 278 834 796** | **SOTA** | +0.975505% | — | updated 2026-11-23 | [Five-cube matching tail layer](verifications/improved/dim82-83-gamma72-norm4-tail-weave/) | — |
| 84 | 6 218 176 441 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [12D tail: Takhanov et al. 2026](https://arxiv.org/abs/2606.18984) *(derived)* | **6 292 644 032** | **SOTA** | +1.197579% | — | updated 2026-11-23 | [Signed packets and additional norm-four tails](verifications/improved/dim84-85-gamma72-norm4-tail-weave/) | — |
| 85 | 6 218 176 754 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [13D tail: Zinoviev–Ericson 1999](https://www.mathnet.ru/eng/ppi457) *(derived)* | **6 297 321 110** | **SOTA** | +1.272790% | — | updated 2026-11-23 | [Signed packets and additional norm-four tails](verifications/improved/dim84-85-gamma72-norm4-tail-weave/) | — |
| 86 | 6 218 177 532 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [14D tail: Ganzhinov 2022](https://arxiv.org/abs/2207.08266) *(derived)* | **8 009 440 206** | **SOTA** | +28.806876% | — | updated 2026-11-23 | [Larger ternary QR–Pless phases](verifications/improved/dim86-90-qr-pless-phase7906/) | — |
| 87 | 6 218 178 164 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [15D tail: Leech–Sloane 1971](https://doi.org/10.4153/CJM-1971-081-3) *(derived)* | **8 161 875 776** | **SOTA** | +31.258313% | — | updated 2026-11-23 | [Larger ternary QR–Pless phases](verifications/improved/dim86-90-qr-pless-phase7906/) | — |
| 88 | 6 218 179 920 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [16D tail: Barnes–Wall 1959](https://doi.org/10.1017/S1446788700025064) *(derived)* | **13 361 878 540** | **SOTA** | +114.884077% | — | updated 2026-11-23 | [Larger ternary QR–Pless phases](verifications/improved/dim86-90-qr-pless-phase7906/) | — |
| 89 | 6 218 181 330 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [17D tail: Cohn–Li 2024](https://arxiv.org/abs/2411.04916v1) *(derived)* | **15 185 856 402** | **SOTA** | +144.217008% | — | updated 2026-11-22 | [Restricted Reed–Solomon axis code](verifications/improved/dim89-96-rs-axis-code-repack/) | — |
| 90 | 6 218 183 254 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [18D tail: Cohn–Li 2024](https://arxiv.org/abs/2411.04916v1) *(derived)* | **21 956 424 500** | **SOTA** | +253.100312% | — | updated 2026-11-27 | [QR16 constant rails](verifications/improved/dim90-qr16-constant-rails/) | — |
| 91 | 6 218 187 548 | [Nebe Γ72 (2010 preprint; 2012 journal)](https://arxiv.org/abs/1008.2862v3) ⊕ [19D tail: Ho 2026](https://arxiv.org/abs/2603.10425) *(derived)* | **25 923 338 000** | **SOTA** | +316.895402% | — | updated 2026-11-22 | [Non-Steiner triality append](verifications/improved/dim91-93-nonsteiner-triality-append/) | — |
| 92 | 8 589 934 592 | [Duursma–Greferath–Litsyn–Schmidt nonlinear Golay code (2001)](https://doi.org/10.1109/18.923742) *(shortened)* | **34 513 272 592** | **SOTA** | +301.787374% | — | updated 2026-11-22 | [Non-Steiner triality append](verifications/improved/dim91-93-nonsteiner-triality-append/) | — |
| 93 | 17 179 869 184 | [Duursma–Greferath–Litsyn–Schmidt nonlinear Golay code (2001)](https://doi.org/10.1109/18.923742) *(shortened)* | **49 546 479 128** | **SOTA** | +188.398466% | — | updated 2026-11-27 | [Long-radius heads with exact Z8 coset shells](verifications/improved/dim93-z8-long-radius-shell/) | — |
| 94 | 34 359 738 368 | [Duursma–Greferath–Litsyn–Schmidt nonlinear Golay code (2001)](https://doi.org/10.1109/18.923742) *(shortened)* | **74 147 571 308** | **SOTA** | +115.797834% | — | updated 2026-11-28 | [Concentrated six-coordinate signed layer](verifications/improved/dim94-95-concentrated-six-coordinate-supports/) | — |
| 95 | 68 719 476 736 | [Duursma–Greferath–Litsyn–Schmidt nonlinear Golay code (2001)](https://doi.org/10.1109/18.923742) *(shortened)* | **117 097 244 644** | **SOTA** | +70.398918% | — | updated 2026-11-28 | [Concentrated six-coordinate signed layer](verifications/improved/dim94-95-concentrated-six-coordinate-supports/) | — |
| 96 | 137 438 953 472 | [Duursma–Greferath–Litsyn–Schmidt nonlinear Golay code (2001)](https://doi.org/10.1109/18.923742) *(derived by sign embedding)* | **209 300 845 920** | **SOTA** | +52.286408% | — | updated 2026-11-28 | [Concentrated six-coordinate signed layer](verifications/improved/dim96-concentrated-six-coordinate-supports/) | — |

## Recent updates

**4 December 2026** — The [joint octad–star rebuild](verifications/improved/dim40-joint-octad-star-rebuild/) proves **1,140,183 in 40D**, 1,008 above Carder. The exact replay checks all layer interfaces.

**4 December 2026 · 33D gains two.** Move the spare coordinate of the dense layer and split one antipodal pair into two. All of Carder’s octad supports and individually listed directions remain. [Exact 370,590 replay](verifications/improved/dim33-recentered-dense-split/).

**4 December 2026 · 34D gains two.** One dense antipodal pair splits into two. Changing sign parity on 220 complete octads keeps the full support stock and all sparse directions. [Exact 391,010 replay](verifications/improved/dim34-dense-pair-split/).

**4 December 2026 · 35D gains four.** Split two antipodal pairs of dense directions into four pairs and flip the common sign parity on 32 octads. All of Carder’s supports, stars, roots and heads remain. [Exact 415,372 replay](verifications/improved/dim35-dense-pair-splits/).

**4 December 2026 · 38D follow-on.** Three coordinated octad substitutions and 13 full star families give a further 12 points, for [662,552 with an offline exact verifier](verifications/improved/dim38-carder-three-swaps-662552/).

**4 December 2026 · 38D reclaimed.** Eight compatible star families insert 128 rays while removing only 112 roots, because the exchanged families share signed root deletions. Carder's 3,106 octads and the square-lift dense bank are unchanged. [Exact 662,540 construction and standalone replay](verifications/improved/dim38-carder-octads-star-root-662540/).

**3 December 2026 · Atlas replacements in 67D and 68D.** New verified lower bounds **454,420,744** (+4,096) and **486,115,098** (+49,152). [Construction and exact replay](verifications/improved/dim67-68-multi-atlas-replacement/).

**3 December 2026 · 68D gains 36,864.** Reinsert 24 whole fibres on an empty atlas hyperplane with a new cubic shift, paying for six conflicting sparse banks. Total **486,065,946**. [Construction and exact replay](verifications/improved/dim68-row89-reinsertion/).

**29 November 2026 · 39D gains 50,976.** Six whole cosets of the binary carrier from the new 38D construction fit on a rotated orthoplex in the remaining three coordinates. The new dense layer also restores all 1,824 previously omitted octad signs. Total **834,460**, up from 783,484. [Construction and exact checks](verifications/improved/dim39-binary-orthoplex-cosets-834460/).

**29 November 2026 · 38D reclaimed.** Four affine cosets of a binary `[36,16,10]` code, placed at the vertices of a square in the two remaining coordinates, give 262,144 dense vectors. Together with the credited sparse layers of [P. Carder, 2026 release](https://doi.org/10.5281/zenodo.24619144), the total is **660,280**, up 8,192 from Carder's 652,088. [Construction and exact checks](verifications/improved/dim38-binary-square-cosets-660280/).

**29 November 2026**: A [coupled three-colour exchange](verifications/improved/dim29-three-colour-restore/) reassigns ten antipodal tail pairs and restores two midpoint fibres, raising **29D to 232,248** (+4 over the previous verified witness; +18 over Takhanov’s 232,230).

28 November 2026 — [Jointly rephased Hamming banks transferred to 61D](verifications/improved/dim61-joint-hamming-transfer/) give **122,604,210** contacts, up **2,279,424** (+1.8944%) from 120,324,786. The construction adds 1,113 full banks and preserves old support populations; it does not assert that all old sparse vectors are unchanged.

28 November 2026 — [Joint parity rephasing](verifications/improved/dim60-joint-parity-banks/) raises **60D to 86,423,592**, up **3,569,664** (4.308%) from 82,853,928. It preserves every old support's population, not every old vector, and adds 1,813 verified sign banks.

28 November 2026 — Sixteen [affine-translate sign banks](verifications/improved/dim60-affine-translate-banks/) add **32,768** points to the verified D4-fold configuration, with no deletions, raising **60D to 82,853,928**.

**28 November 2026**: A [four-body colour switch](verifications/improved/dim29-four-body-restore/) restores a missing tail pair, giving **232,244 in 29D** (+2 over the shared-tail splice; +14 over Takhanov’s 232,230).

**28 November 2026**: A [shared tail-antipode reflection](verifications/improved/dim29-shared-tail-reflection/) raises **29D to 232,242** (+6 over the preceding exact construction; +12 over Takhanov’s 232,230). The ten new rows need only four distinct old rows removed; the entire predecessor equator is retained.

27 November 2026 — A separate long-head shell raises **93D to 49,546,479,128** (+819,200), retaining all 46 full preceding fibres and the complete sparse stock. [Exact replay](verifications/improved/dim93-z8-long-radius-shell/).

**27 November 2026** — Folding eight affine-cube coordinates into four D4 head coordinates raises **60D to 82,821,160** (+13,116,536, or 18.82%), with an exact guarded sparse layer. [Exact replay](verifications/improved/dim60-d4-affine-cube-fold/).

**27 November 2026** — Independent linear selectors in the contracted quadratic conflict graph double the 63D spike layer and raise **63D to 234,222,852** (+2,031,616), preserving all non-spike points. [Exact replay](verifications/improved/dim63-doubled-spike-quotient/).

**27 November 2026** — Opposite-tail three-donor groups on paired body sites raise **65D to 424,312,658** (+135,166), retaining 30 signed atlas fibres. The four-site layer uses the same cited existence theorem. [Exact replay](verifications/improved/dim65-pair-triple-rails/).

**27 November 2026** — A marked QR16 construction with all old QR15 phase banks retained raises **90D to 21,956,424,500** (+3,620 vs the previous package). Its 4,378 new rays replace the previous 758; they are not counted together. [Proof and exact replay](verifications/improved/dim90-qr16-constant-rails/).

**26 November 2026** — A new weight-18 QR shell over an equal-size rephased QR15 replacement raises **90D to 21,956,420,880** (+758). The packed witness verifies every new cross-layer constraint and retains the previous-size base. [Proof and exact replay](verifications/improved/dim90-qr18-marked-pencil/).

26 November 2026 — Transferring the scaled D4 projection and rational heads from P48m to P48n gives **7,655,249 in 45D** (+36). [Proof and exact replay](verifications/improved/dim45-p48n-d4-heads/).

26 November 2026 — Replacing the P48m normal frame and adding two compatible families raises 45D to **7,655,213** (+122 from the preceding certificate). [Proof and exact replay](verifications/improved/dim45-p48m-d4-heads/).

26 November 2026 — A new scaled D4 embedding in P48m and rational heads give **7,655,091 in 45D** (+35). [Proof and exact replay](https://github.com/alexlegeartis/KissingNumbers/tree/91c1bef4ebe42f0b774adb0f29b069af2697d481/verifications/improved/dim45-p48m-d4-heads/).

**23 November 2026 — 60–63D signed support banks.** Transferred guards and Delsarte–Goethals spike banks give **68,721,704**, **118,850,346**, **172,734,988**, and **232,191,236** in dimensions 60–63, respectively. [60–61D replay](verifications/improved/dim60-61-rm80-guard-transfer/) · [62–63D replay](verifications/improved/dim62-63-dg-spike-banks/).

**23 November 2026 — **Spike-amplified Delsarte–Goethals layers add **982,920** contacts in 60D and **1,474,440** in 61D, for **69,704,624** and **120,324,786** respectively. [Exact replay](verifications/improved/dim60-61-dg-spike-banks/).

**23 November 2026 — **Replacing the Barnes–Wall tail by the 1,154-point Zinoviev–Ericson code raises **85D to 6,297,176,738** (+2,055,936). [Exact replay](verifications/improved/dim85-gamma72-ze99-tail/).

**23 November 2026 — **Split-amplitude Delsarte–Goethals replacements raise **64D to 422,673,152** (+4,194,176) and **65D to 422,678,354** (+3,678,080). The 65D four-site count inherits its existing theorem. [Exact replay](verifications/improved/dim64-65-dg-split-amplitudes/).

**23 November 2026** — Using complete antipodal small-dimensional tails raises **82D to 6,269,068,246** (+14,289,094) and **83D to 6,278,746,180** (+13,542,662), with the Γ72 carrier unchanged. [Exact replay](verifications/improved/dim82-83-gamma72-antipodal-tails/).

**23 November 2026** — Rephasing the overlapping sparse banks and adding off-axis donors raises **66D to 434,471,332**, **67D to 454,416,648**, and **68D to 486,029,082** (+83,966, +348,160 and +638,976). [Exact replay](verifications/improved/dim66-68-dg-rephased-banks/).

**23 November 2026** — Choosing the sign of the norm-eight component separately gives **6,269,087,562 in 82D** (+3,172) and **6,278,767,980 in 83D** (+11,040). [Exact replay](verifications/improved/dim82-83-gamma72-signed-apron/).

**23 November 2026** — Signed norm-4+8 packets with the Zinoviev–Ericson tail raise **85D to 6,297,207,062** (+30,324). [Exact replay](verifications/improved/dim85-gamma72-signed-apron/).

**23 November 2026** — A separate norm-four tail layer gives **6,292,644,032 in 84D** (+255,920 over its preceding public construction) and **6,297,321,110 in 85D** (+114,048 over its signed-mask result). [Exact replay](verifications/improved/dim84-85-gamma72-norm4-tail-weave/).

**23 November 2026** — Delsarte–Goethals layers on D4 tail roots raise **66D to 434,387,366**, **67D to 454,068,488**, and **68D to 485,390,106** (+247,808, +929,792, and +2,052,096). [Exact replay](verifications/improved/dim66-68-dg-d4-tail-donors/).

**23 November 2026** — The D9 root system and an even octad layer give **6,251,562,978 in 81D** (+39,168). [Exact replay](verifications/improved/dim81-gamma72-d9-octad/).

**23 November 2026** — A fourth Delsarte–Goethals spike prefix using a Kerdock subcode gives **173,733,268 in 62D** (+15,360). [Exact replay](verifications/improved/dim62-dg-fourth-kerdock/).

**23 November 2026** — A separate norm-four layer raises **82D to 6,269,102,538** (+14,976) and **83D to 6,278,834,796** (+66,816); the 83D construction uses a perfect matching of the five-cube. [Exact replay](verifications/improved/dim82-83-gamma72-norm4-tail-weave/).

**23 November 2026** — An eight-for-six pure-tail exchange raises **59D to 56,969,166** (+2), with all mixed stock unchanged. [Exact replay](verifications/improved/dim59-p48-signed103/).

**23 November 2026** — A signed pure-tail trade raises **59D to 56,969,164** (+7), keeping all weighted and mixed families. [Exact replay](verifications/improved/dim59-p48-signed101/).

**23 November 2026** — Independent packet choices for each signed tail raise **82D to 6,269,084,390** (+16,144) and **83D to 6,278,756,940** (+10,760). [Exact replay](verifications/improved/dim82-83-gamma72-signed-packets/).

**23 November 2026** — Three-site donors on a tail diagonal raise **66D to 434,139,558**, **67D to 453,138,696**, and **68D to 483,338,010** (gains of +1,327,106, +1,335,298, and +1,409,026). Two additional atlas hyperplanes and the unused coordinate poles raise **65D to 424,177,492**. [Exact replay](verifications/improved/dim65-68-dg-diagonal-triples/).

**23 November 2026 — **Three-site Delsarte–Goethals replacements raise **65D to 424,169,298** (+1,310,720). The four-site count retains its theorem dependency. [Exact replay](verifications/improved/dim65-dg-three-site-donors/).

**23 November 2026 — **Replacing the 7,812-word ternary phase code by an exact 7,906-word one raises **86D to 8,009,440,206**, **87D to 8,161,875,776**, **88D to 13,361,878,540**, and **90D to 21,956,420,122**. The QR–Pless construction does not use the Nebe lattice. [Exact replay](verifications/improved/dim86-90-qr-pless-phase7906/).

**23 November 2026 — **Retaining 44 hyperplanes alongside the split-amplitude donors raises **65D to 422,858,578**, **66D to 432,812,452**, **67D to 451,803,398**, and **68D to 481,928,984**. [Exact replay](verifications/improved/dim65-68-dg-retained-atlas/).

**23 November 2026 — **Three omitted prefixes give **173,717,908** in 62D (+982,920), replacing the single spike layer. [Exact replay](verifications/improved/dim62-dg-three-prefixes/).

**23 November 2026 — 62D two-mark heads.** Adds **1,854,464** to reach **172,134,412** (+1.09%). [Exact replay](verifications/improved/dim62-two-mark-diagonals/).

**23 November 2026 — 84D and 85D shared phases.** The combined profile refill and triple reallocation give **6,292,388,112** and **6,295,120,802**, respectively. [Exact replay](verifications/improved/dim84-85-all-profiles-append/).

**22 November 2026 — 62D partial nonary refill.** An exact sign exchange adds 1,914 and retires 971 old rays, producing **126,571,579** (+943). [Proof and replay](verifications/improved/dim62-partial-nonary-refill/).

**22 November 2026 — 71D single-block refill.** Keeping the entire norm-ten slice, a Leech-block exchange adds 81,952 rays and removes 4,600, giving **2,623,656,288** (+77,352). [Exact proof and replay](verifications/improved/dim71-gamma72-single-block-refill/).

**22 November 2026 — Half-root Γ72 shells.** Exact lattice shells improve **eight bounds in 77–84D**; the largest gains over the preceding certificates are **3,314,392** each in 81D and 82D. [Proof and replay](verifications/improved/dim77-84-gamma72-half-root-shells/).

Expand a week for the main milestones; follow its history link for the full dated sequence, intermediate values and proof notes. Current bounds are in the table above.

**40D, provenance.** The [joint octad–star rebuild](verifications/improved/dim40-joint-octad-star-rebuild/) is the current certificate. Smart’s octads with published Edel–Rains–Sloane layers gave the external **1,139,120** and previously surpassed our P48q construction at **1,126,365**. The historical +39 came from our [QR48 central-word split with an exact forty-daughter shell](verifications/improved/dim40-qr-central-split/). The older **1,092,000** belongs to [Dorofeev–Sun–Wang](https://arxiv.org/html/2607.20359v4). [External comparator replay](verifications/recovered/dim40-smart-ers/).

A joint short-layer exchange in the \(P_{48q}\) complement takes **40D to 1,126,365** (+38 over the \(P_{48n}\) construction). [Exact replay](verifications/improved/dim40-p48q-affine-refill/).

Individual Coxeter–Todd triangle switches and a three-block phase refill raise **36D to 502,902** (+81). [Exact replays](verifications/improved/dim36-ct-triangle-refill/).

<details>
<summary>16–22 November 2026 (through 19 November)</summary>

A larger radical support packing takes **37D to 544,474** (+10,610 over the original QR result). [37D proof](verifications/improved/dim37-qr-radical-families/). The [536,440-point intermediate](verifications/improved/dim37-qr-shared-stars/) is retained.

A [root–star matching exchange](verifications/improved/dim33-root-star-exchange/) raises the repository construction to **370,556 in 33D**, +28. This remains 12 below [Philip Carder's 370,568](https://doi.org/10.5281/zenodo.24577266), which is listed by Cohn and was [independently replayed](common/carder_33d_replay_20261128.md).

Earlier joint repacking raised **33D to 370,528** (+112). [Exact 33D proof](verifications/improved/dim33-joint-signed-refill/).

Four octad swaps raise **34D to 391,004** (+12). [34D proof](verifications/improved/dim34-octad-switches/).

Joint signed-star and root repacking raises **35D to 415,360** (+2). [35D proof](verifications/improved/dim35-joint-star-root/).

A coordinated pair of octad switches raises **38D to 652,076** (+4). A nonlocal Coxeter–Todd phase rebuild raises **36D to 502,821** (+54). [38D proof](verifications/improved/dim38-qr-octad-switches/) · [36D proof](verifications/improved/dim36-ct-nonlocal/).

QR coordinate compression gives **533,864 in 37D** (+27,155) and **643,836 in 38D** (+32,038). [Exact proofs](verifications/improved/dim37-38-qr-merge/).

Rebuilding the Coxeter–Todd cell layer raises **36D to 502,767** (+945) and **37D to 506,709** (+1,071). [Exact proof](verifications/improved/dim36-37-ct-cell-rebuild/).

Triangular Hamming latitudes raise **38D to 611,798**, a gain of 160. [Exact proof](verifications/improved/dim38-triangle-hamming/).

A rebuilt 10D section of a 27D Leech-based code gives [**201,204 in 26D**](verifications/improved/dim26-section-rational-kernel/), 12 above [Takhanov’s 201,192](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). The earlier alternate construction tied Takhanov at 201,192. Fixed-projection obstructions cover the 26D and 27D comparison witnesses. [26D and 27D research](research/26_27_native_projection_obstructions_20261118/)

A [two-colour midpoint switch](verifications/improved/dim29-kempe-tail-switch/) gives **232,236 in 29D**, six above [Takhanov’s 232,230](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2) and 79 above our preceding witness. It reorients 3,792 full antipodal fibres and replaces six singletons with pairs.

The earlier 29D projected-grid search gives **232,157**, 3 above the preceding repository witness and 4 above Takhanov’s v0.1 release. [14-for-11 even-grid exchange](verifications/improved/dim29-even-grid-exchange/).

Exact exchanges give **223,528 in 28D**, **248,506 in 30D**, and **251,524 in 31D**. [28D proof](verifications/improved/dim28-takhanov-root-exchange/) · [30D proof](verifications/improved/dim30-row-midpoint-packing/) · [31D proof](verifications/improved/dim30-31-midpoint-exchanges/).

A Gram-dominated E6 assignment strengthens 94D to 73,016,281,804 points. Direct high-dimensional layers strengthen 79–96D, while planar-head compression improves 70D. Mixed-shell sections and code constructions also advance 68–69D and 71D. Cohn’s current table explicitly credits this repository in 18D and 25–46D.

[Full weekly history and verification links](HISTORY.md#week-2026-11-16).

</details>

<details>
<summary>9–15 November 2026</summary>

Exact exchanges and certificate unions advance 26–31D; affine sign families and Gamma72 sections strengthen 61–69D. Further 25D, 36–37D and 49–60D refinements retain their independent proof packages.

[Full weekly history and verification links](HISTORY.md#week-2026-11-09).

</details>

<details>
<summary>2–8 November 2026</summary>

Algebraic completions, latitude exchanges, Coxeter–Todd switches and pointwise P48 refills improve several lower- and higher-dimensional constructions.

[Full weekly history and verification links](HISTORY.md#week-2026-11-02).

</details>

<details>
<summary>26 October–1 November 2026</summary>

Joint replacements, shared parity repairs and nonlinear-code sections broaden the construction families. The nonlinear parent attribution is corrected explicitly; its published contribution is separated from our added layers.

[Full weekly history and verification links](HISTORY.md#week-2026-10-26).

</details>

<details>
<summary>19–25 October 2026</summary>

Midpoint replacements, joint Leech layers, phase codes and nearest-coset constructions establish the earlier checkpoints. Their superseded values remain part of the research record.

[Full weekly history and verification links](HISTORY.md#week-2026-10-19).

</details>

## Reproducing the results

```bash
python audit.py --repository-only  # registry and repository consistency
python run_all.py --sota           # current construction replay suite
```

These commands have different verification scopes. See [coverage and inherited inputs](SOTA_VERIFY.md), [full reproduction instructions](RESEARCH_GUIDE.md#reproducing-everything), and [requirements](RESEARCH_GUIDE.md#reproducing-everything). Use `--skip-paper` for the documented deferred-manuscript workflow; do not interpret a quick audit as a complete geometric replay.

## Licence, citation, and how this was made

MIT (see [LICENSE](LICENSE)). [CITATION.cff](CITATION.cff) supplies GitHub’s
“Cite this repository” metadata. For the verified constructions and code, cite
the dated repository snapshot rather than the older manuscript:

> A. Kravatskiy, *Kissing numbers: new lower bounds in dimensions 18 through 96, with verification packages*, repository snapshot 2026.11.25, Nov. 25, 2026. [Online]. Available: [GitHub, commit `457c3d1`](https://github.com/alexlegeartis/KissingNumbers/tree/457c3d1dd85fba09aa9c252ba66a837b69afd231).

For a construction published after this snapshot, cite the specific commit
containing its verification package. The manuscript PDF is a separate, older
checkpoint.

The constructions, the verification code and the write-ups in this repository were developed
by the author working with **Claude Code** (Anthropic), **ChatGPT Pro (GPT 6)**, and **Astra & Sol 6.1 in Codex**. The repository is deliberately
structured so that someone else can pick it up the same way: every package states its idea in
prose before its code, every negative result says what was tried and why it failed, and
`KNOWLEDGE.md` is the full working record — 160 sections, most of them about things that
did not work.

Alexey Kravatskiy, MIRIAI (Moscow Independent Research Institute of Artificial Intelligence),
Moscow, Russia. [kravatskii.a@miriai.org](mailto:kravatskii.a@miriai.org)
