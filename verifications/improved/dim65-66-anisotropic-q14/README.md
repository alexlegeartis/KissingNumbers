# 65D and 66D: anisotropic quadratic-quotient support banks

| Dimension | Previous verified project lower bound | New verified lower bound | Net gain | Current registry |
|---|---:|---:|---:|---:|
| 65 | 425,170,770 | **428,888,834** | +3,718,064 (+0.874%) | 429,784,834 |
| 66 | 434,471,332 | **436,988,678** | +2,517,346 (+0.579%) | 437,862,150 |

Start with the **64D** base of **423,592,704** in [rank-30 guard transfer](../dim64-65-rank30-guard-transfer/README.md), not the previous 65D or 66D layout. Keep all its zero-tail sparse and four-site points, and replace its dense profile layer by the published diagonal triple profile in a single tail direction. All original 40,863 zero-tail support banks keep their full size and signs. The new quadratic-quotient outer layer is not a marginal rephase or a geometric superset of either preceding higher-dimensional configuration. The inherited base and comparison rows are pinned at [6c2d2126b86a92c902a43610e1dfe5d5f1e3d866](https://github.com/alexlegeartis/KissingNumbers/tree/6c2d2126b86a92c902a43610e1dfe5d5f1e3d866). Independent historical comparison: [Edel–Rains–Sloane](https://arxiv.org/abs/math/0207291) give 331,737,984 in 64D; orthogonal sums with a two-point or six-point tail yield 331,737,986 or 331,737,990 respectively. The claims are verified lower bounds, not optimality or exhaustive worldwide-priority claims.

## Why the new bodies cost no old sparse banks

Let $R$ be the dimension-30 binary span of RM(2,6) and the 80 published homogeneous cubic labels evaluated at the 64 binary positions. Every old weight-16 support comes from $R$. By checking the independent or redundant generating rows, $R$ is doubly even and self-orthogonal. On even binary words write $Q(x)=\mathrm{wt}(x)/2\bmod2$; its exact polarization is $Q(x+y)-Q(x)-Q(y)=x\cdot y\pmod2$.

The new supports have weight 14 and lie in selected cosets $R+q$ with $q\in R^\perp$ and $Q(q)=1$. The row $q$ is the homogeneous cubic indicated by the unsigned coefficient mask. Thus all words in that coset have weight 2 modulo 4. These are words in RM(3,6), whose only positive weights below 14 are 8 and 12. The latter gap also follows from [Kasami–Tokura (1970)](https://doi.org/10.1109/TIT.1970.1054545), but the checker independently derives it: enumerate the orbits of cubic coefficients under the six cyclic transvections, then independently replay all $2^{22}$ translates of each of the six orbit representatives by RM(2,6). The cyclic transvections generate all directed elementary transvections by commutators along simple paths. The homogeneous cubic coefficients transform by the exterior-cube representation since terms with a repeated variable drop to degree at most two. Lower-degree terms are absorbed in the quadratic translate. In particular a word of $R+q$ has weight at least 14.

Put magnitude-one body entries on a new support $S$, with a tail of squared length 2. Its squared norm is 16. For every old support $T$ of weight 16 in $R$, $S+T\in R+q$ has weight at least 14. Hence $|S\cap T|\le8$; no old signing rephase or deletions are needed. For the retained ordinary dense words, the body dot is at most 14 with comparison limit 16. For a split-amplitude dense point the worst four pattern bounds, according as its two marked sites hit the new support, are (14, 13+28/5, 13+29/20, 12+28/5+29/20). All are at most half the geometric mean of the squared norms $38185/400$ and 16. The old four-site vectors give raw dot at most four, exactly their threshold. This exhausts the types in the pinned 64D base; that base’s detailed internal proof is inherited, not re-executed by this incremental checker.

## Stronger dense stock: use the published triple geometry on one tail line

Starting from the same unweighted 335,544,320-word dense mother stock, remove the entire 4,194,304 net-point split upgrade, not any additional sparse or ordinary four-site points. Choose the 21 disjoint body triples, distinct cubic groups and 131,072 owners per group given in the pinned [diagonal-triple source](../dim65-68-dg-diagonal-triples/). Use the three published rational profiles for 66D. Relative to the owner they multiply the three marked body coordinates by the first three entries and place the last entry on **both** original axes (in units of \(10^{-5}\)):

| First body | Second body | Third body | Each tail coordinate |
|---:|---:|---:|---:|
| \(-558229\) | \(105952\) | \(154047\) | \(40547\) |
| \(160809\) | \(-557420\) | \(100000\) | \(40547\) |
| \(103127\) | \(157232\) | \(-557870\) | \(-40547\) |

The tails lie on a single line, so map that line isometrically into the target 65D or 66D tail space. The ordinary coordinates and inherited dense–dense products do not change. The dense component adds \(21\cdot2\cdot131072=5,505,024\) net points to the unweighted mother, so the difference against the split profile is \(1,310,720\) points. Do not add any of the unrelated old atlas heads, tagged supports or poles from the diagonal-triple construction.

The old zero-tail and new norm-16 sign banks all have even parity and all their supports are orthogonal to the entire old binary dense mother space. When a bank contains the one negative marked multiplier of a donor, there must be a differing sign at some body coordinate. All present magnitudes are at least one, so reduce the absolute-magnitude sum by two. The other 61 ordinary sites keep magnitude one, and the new heads have squared norm two, so their absolute tail dot with an old donor is bounded by \(2(40547/100000)\), regardless of the line chosen. For all eight subsets of the three marks and each profile the verifier checks the mixed gates by exact integer squares, with the appropriate old norm \(61+\sum_{\rm marks}p_i^2+2t^2\). The ordinary four-site vectors give raw dot at most \(1+\sum_{\rm marks}|p_i|\). The pure tail points satisfy the gate by the donor’s tail norm. Both source files establishing the old dense profile and its site assignments are Git-blob pinned; the inherited 21-group DG distance premise is in the diagonal-triple source rather than implied by our incremental angle checks.

## Paired heads and exact affine sign books

For 65D use the cubic marker $q=2422$ and the two tails $\pm\sqrt2 e_1$. For 66D use $q=2422,5073,6823$, respectively on the three antipodal axes of the regular hexagon of radius $\sqrt2$. Every difference of two distinct selected cosets again has $Q=1$, verified on its two cubic representatives. Different cosets therefore give support intersections at most seven. Distinct tail axes have inner product $\pm1$, so all mixed-coset raw products are at most eight. Pure tail rays (two poles or all six hexagon vertices) are added too; the tail of an ordinary new normalized ray has length $\sqrt2/4<1/2$.

On each support $S$ at its designated positive tail, place a binary [14,9,4] shortened extended-Hamming sign coset. Its columns are the literal distinct 4-bit labels $\ell_i$ followed on the check side by the common overall parity row, i.e. columns $(1,\ell_i)$. The five rows are independent since a proper affine hyperplane in $\mathbb F_2^4$ has only eight labels. Distinct points in a sign bank differ in at least four places; the maximum full same-tail dot is $14-2\cdot4+2=8$. For the negative tail take the exact negatives of the positive body signs. The all-one length-14 word is even but does not belong to the shortening: its full extension by two zeros would be distance two from the all-one word of the [16,11,4] extended Hamming code. Thus across the two tails on one support the two sign patterns differ in at least two places, giving dot at most $14-2\cdot2-2=8$. Across different supports within one coset, the verifier checks overlap is at most eight, so opposite heads already clear. At the same head, overlaps of at most six are free. On every bigger overlap the checker finds a shared check contained in the intersection on which the two affine cosets impose opposite parity. One actual sign mismatch then brings the body dot at most six. Simultaneous completion of the partial sign books allows thousands of such shared six-, seven-, or eight-site faces without reducing the 512 signs in any bank.

The three literal support counts are $3892,3914,3996$, with 1024 rays per support, including both tails. The 65D total is $423592704+1310720+3892\cdot1024+2$; the 66D total is $423592704+1310720+(3892+3914+3996)\cdot1024+6$. Keeping the embedded split-amplitude 64D carrier instead gives the separate conservative bounds 427,578,114 and 435,677,958.

## Exact replay

From the root of the repository (or replace the dot by its checkout path), run the standalone program with Node.js and no solver:
```sh
node verifications/improved/dim65-66-anisotropic-q14/verify.cjs . \
  verifications/improved/dim65-66-anisotropic-q14/w2422.bin
node verifications/improved/dim65-66-anisotropic-q14/verify.cjs . \
  verifications/improved/dim65-66-anisotropic-q14/w2422.bin \
  verifications/improved/dim65-66-anisotropic-q14/w5073.bin \
  verifications/improved/dim65-66-anisotropic-q14/w6823.bin
```
Each input record is 16 bytes, with an unsigned little-endian 64-bit support mask, seven bytes of little-nibble labels for the fourteen occupied positions in order, and an affine syndrome of at most five bits (bit 0 is overall parity). The verifier checks the old cubic seed by SHA-256, exact weight/gap/coset hypotheses, all new label assignments, and all dangerous same-head support overlaps. No search logs or floating-point tolerances are required. If using base64 text fixtures instead of binary files, concatenate the numbered parts without adding any whitespace and decode before running the verifier.
