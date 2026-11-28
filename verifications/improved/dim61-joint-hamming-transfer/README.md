# 61D: transfer jointly rephased Hamming banks without shortening them

**122,604,210** kissing points in dimension 61, an exact improvement of **2,279,424 (+1.8944%)** over this project's verified **120,324,786**. Add **1,113** weight-16 supports with 2,048 sign rows per support, all unmarked. Keep the population on every prior support and preserve the previous dense carrier, 1,474,560 Delsarte–Goethals spikes, all 8,555 affine four-sets and both remaining tail poles. Some existing sign charts change; the construction need not contain every old sparse vector at its old location.

The previous geometry is [the verified 61D DG-spike construction](../dim60-61-dg-spike-banks/), commit `65a86a74d5872286cb53c43bf0f1f42980b2bfb1` at admission. Separately, [Kamenetsky, arXiv:2611.01906v1, Table 3](https://arxiv.org/html/2611.01906v1#S6) proves the published external comparison 60,057,914. The current result is a verified lower bound, not an upper bound or claim of global priority.

## What transfers from 60D

The principal carrier uses 60 ordinary coordinates after deleting the four marks \(F=(0,20,41,61)\), and one tail axis. The 60D affine-D4 proof used additional weights/sign rules on four body sites \(P\), but none of those sites is a special sparse mark in the 61D carrier. Consequently transferred supports that used to carry three \(P\)-marks need not be shortened here, and live with their entire Hamming sign bank. The transfer is not a union of two complete kissing configurations. The candidate pool consists of the [60D joint-phase support set](../dim60-joint-parity-banks/) and translates/auxiliaries of those weight-16 masks. Every actual new mask must pass 61D's own geometry and the separately verified incidence of its 8,511 marked old banks; we do not inherit any 60D phase or assume these different stock sets coincide.

Old unmarked full support count 12,750. Old marked count 4,241 at tail \(+1\) (dummy coordinate 0) and 4,270 at tail \(-1\) (dummy coordinate 20). For a support with the dummy site, fix that sign plus and use even total parity; this leaves exactly 1,024 signs. Unmarked uses odd parity and all 2,048 signs. Exact previous sparse stock is \(12,750\cdot2,048+(4,241+4,270)\cdot1,024=34,827,264\).

Each new support has weight 16, avoids \(F\), and is binary orthogonal to all 22 quadratic/affine generating truth tables and all 80 literal cubic representatives of the old dense code. A new bank has no tail. It needs a shared 8-face with opposite parity on any size-9 or size-10 intersection with a retained or earlier-added bank; size ≤8 is automatically safe. The companion checker independently verifies every pair involving a new support and rejects any larger overlap. All 5,660 inherited 61D guard equations stay exactly as prescribed; the new witness adds 5,443 further equations (one per dangerous support pair). New 8-faces always use ordinary sites. For any old guard that includes a dummy site in both banks, its bit is fixed to zero in both, so opposite parities force an ordinary mismatch. This subtracts at least two from the potential raw norm-16 dot and restores the limit 8. The marked/marked fixed-direction subtraction and norm are inherited.

On each support the resulting affine equations include total parity, have consistent prescribed phases, and every nonzero homogeneous row other than total parity has weight eight. Taking the independent rows modulo total parity, their column classes have equal sizes by binary character orthogonality. Bisect the classes until all sixteen columns are distinct, giving columns \((1,a)\) for every \(a\in\mathbb F_2^4\); the new independent checks may have phase zero. The completed rank-five system defines a translate of the extended Hamming \([16,11,4]\) code. It forbids one-, two-, and three-site differences, so same-support pair angles clear. Its dual has no weight-one word, so fixing one dummy sign halves a marked bank exactly. The checker replays this rank and equal-class test; it does not trust the search.

## Mixed angles and count

Against any retained dense point, an unmarked new bank's original signs disagree at least once because the dense parent is orthogonal to its support and the sparse signs have odd parity. Hence its ordinary raw dot is at most 14, and its tail dot zero. The dense norm squared is at least 60. Against a DG spike of ordinary amplitude \(a\), sign disagreement gives at most \(13+a\), still below the norm-scaled threshold; the two inherited amplitudes \(29/5,43/8\), with their matching tail magnitudes \(7/4,3/5\), are checked exactly. Affine four-set dot is at most 4, with no tail contribution from the new bank. The surviving pure tail poles give zero. Rephasing old banks preserves their inherited angle arguments, which use the original mandatory guards, total parity and any fixed dummy sign, not other signs of the earlier completions.

| Layer | Points |
| --- | ---: |
| Four dense RM80 labels | 83,886,080 |
| Original signed sparse banks | 34,827,264 |
| New signed sparse banks | 2,279,424 |
| Delsarte–Goethals spikes | 1,474,560 |
| Signed affine four-sets | 136,880 |
| Two tail poles | 2 |
| **Total** | **122,604,210** |

## Exact verification

From the repository root, run `python verifications/improved/dim61-joint-hamming-transfer/verify.py`, or run `node verifications/improved/dim61-joint-hamming-transfer/verify.cjs .`. An optional second argument gives the witness path. It uses only Node's standard library. It pins the original cubic table and both 61D support/guard source fixtures by SHA-256 and the previously verified DG proof by Git blob. It independently reconstructs the 19,917 original mother supports at the three allowed mark patterns, the 1,344 inherited additions, and all explicit new decisions. The old parent dense minimum-distance certificate stays the published pinned premise. No optimizer, native compiler, or floating comparisons are required for this extension proof.

The JSON payload consists of one eight-byte little-endian physical 64-bit support mask and one guard-count byte per new bank. Each guard has a two-byte little-endian already-present owner ID with the new-side phase at bit 15, then a byte indexing the omitted site/pair in the actual intersection's sorted order. For a pair of positions \(a<b\) this index is \(b(b-1)/2+a\). All bytes must be consumed exactly. No expanded vector dump is needed.

