# 64D and 65D: whole cubic-span support pool and translated parity charts

| Dimension | Previous verified project bound | New verified lower bound | Net gain | Current registry |
|---:|---:|---:|---:|---:|
| 64 | 422,673,152 | **423,592,704** | **919,552** (+0.21756%) | 423,994,112 |
| 65 | 424,312,658 | **425,170,770** | **858,112** (+0.20224%) | 429,784,834 |

The new sparse layer adds 449 complete 2,048-point signing banks. It keeps the population of every one of the 40,414 previous support masks and changes some sparse sign charts, so this is not a geometric superset of the previous construction. The 64D result keeps every nonsparse point. The 65D result transfers the entire new sparse layer, not just the extra banks, and drops all 30 atlas fibres (61,440 points); every other point remains. The 65D four-site layer uses the same Bao–Ji existence theorem and leave-link relabeling as its pinned predecessor. These are construction lower bounds, not upper bounds or worldwide-priority claims. Historical independent context: [Edel–Rains–Sloane](https://arxiv.org/abs/math/0207291) give 331,737,984 in 64D, and embedding plus two orthogonal poles gives the derived 65D comparison 331,737,986.

## A larger support alphabet without larger-angle overlaps

Keep the physical 64-coordinate order of the [split-amplitude predecessor](../dim64-65-dg-split-amplitudes/). Its dense RM(2,6) signs use 80 cubic cosets, but the cubic labels span eight binary dimensions. Generate support masks from the **whole** rank-30 span, not merely from those 80 cubic classes. The verifier groups the 256 actual cubic labels under invertible variable changes modulo lower-degree terms and reconstructs exact truth-table masks from three prototypes:

| Class prototype (cubic coefficient mask) | Number in this span | Weight-16 masks per class | Weight-12 masks per class |
|---:|---:|---:|---:|
| 0 | 1 | 2,604 | 0 |
| 1241 | 240 | 448 | 0 |
| 26159 | 15 | 384 | 32 |

A transvection changes variables by one addition, including any lower-degree correction already absorbed by RM(2,6). Enumerating each prototype's 2^22 quadratic translates confirms that every nonzero word in the span has weight at least 12 and that every weight is divisible by four. Consequently two distinct weight-16 supports intersect in at most ten sites; the only dangerous overlaps are exactly ten and correspond one-to-one to differences among the 480 enumerated weight-12 truth masks. The old 40,414 supports are all in this same span. The verifier independently checks even parity on each new support for all actual dense generator rows, not just a count.

## Co-design the 16-site sign banks

Every support carries an affine translate of the extended Hamming [16,11,4] code with even total parity. On each ten-site overlap impose opposite parity on a common eight-face. The two signs then disagree on at least one common site, reducing their raw dot from ten to at most eight. All 14,723 predecessor guard equations are retained literally, and 3,555 further equations cover exactly all new dangerous overlaps. The verifier derives all new-neighbor lists by looking up the 480 short differences, never trusting an adjacency list.

For each support the homogeneous span of the locally imposed check rows contains the full mask; every other nonzero row has weight eight. The affine phases agree on all dependencies. By binary character orthogonality the independent rows modulo the full mask divide the sixteen sites into equally sized column classes. Complete the chart by repeatedly bisecting these classes, and ultimately give the sites the sixteen distinct four-bit labels. The completed five checks define 2,048 signs, internal Hamming distance at least four. In the search, transporting the partial charts of already compatible banks by translations of the six binary variables supplied useful common-face choices, which were then jointly rephased. The proof uses only the literal final assignment.

## Mixed angles and exact totals

Ordinary dense rows have 64 coordinates ±1, so any new norm-16 sparse row has raw dot at most 16 and satisfies the angular inequality. For every retained 64D and 65D weighted profile, its underlying parent signs restrict with even parity, as do the new sparse signs. If a marked negative multiplier is present, this forces one mismatch with magnitude at least one. All marked-subset inequalities are checked at the literal rational amplitudes. Signed four-site rows have raw dot at most four, and the retained 65D tail poles have zero dot. The verified [65D rail-triple predecessor](../dim65-pair-triple-rails/) provides all nonsparse coordinates, profiles and unchanged pair-gate premises. No atlas angle is assumed for the rephased 65D stock.

The 64D ledger is 422,673,152 + 449 × 2,048 = 423,592,704. The 65D ledger is 424,312,658 + (449 − 30) × 2,048 = 425,170,770. The 65D construction is stated with the same exact four-site existence premise; replacing it by the verified explicit 10,726-support four-site predecessor instead loses exactly 240 points.

## Reproduce

From the root of the repository:

```sh
node verifications/improved/dim64-65-rank30-guard-transfer/verify.cjs .
```

This incremental verifier pins the old cubic table, both sparse witnesses and the complete old guard phase file by SHA-256; it does not rerun the inherited heavy weighted/DG construction verifier. The new witness stores ordered rows, each as one unsigned 64-bit little-endian mask, one guard-count byte, and then three bytes per guard. A guard's first two bytes specify the prior bank index in little-endian order; in the last byte bit 6 is the new bank's phase and the low six bits encode the omitted pair i<j as i+j(j−1)/2 in the ordered ten sites of the common support. Every input byte and guard is consumed exactly. The verifier prints both exact bounds.

