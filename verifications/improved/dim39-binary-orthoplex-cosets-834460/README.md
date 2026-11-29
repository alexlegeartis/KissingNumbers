# 39D orthoplex lift: 834,460 kissing points

This exact 39D construction has **834,460** points, **50,976 more (+6.5063%)** than the [preceding verified 783,484 configuration](https://github.com/alexlegeartis/KissingNumbers/tree/e39d92e8477196b24575cb03e4de2dd29a912656/verifications/improved/dim39-qr-body-parity-783484). The preceding value also appears in [Cohn's table](https://cohn.mit.edu/kissing-numbers/) as checked on 29 November 2026. It uses the square-lift construction principle in dimension 38 but an orthoplex of heads, not the previous 39D QR carrier. It preserves the strong existing sparse supports and restores every sign pattern that the preceding QR dense layer required removing.

| Layer | Points |
| --- | ---: |
| Six affine cosets, each with 65,536 rows | 393,216 |
| 3,424 full signed octads, each with 128 rows | 438,272 |
| Roots | 2,908 |
| Stars | 64 |
| **Total** | **834,460** |

## Dense replacement

Use the binary linear \([36,16,10]\) code \(K\) displayed as construction Sh1 in [Markus Grassl's code tables](https://www.codetables.de/BKLC/BKLC.php?q=2&n=36&k=16). In little-endian bit order the 16 generator words are in `verify.cjs`. The six literal affine representatives, grouped in three opposite-head pairs, are
\[
(0,10788069),\quad(2147489082,2158266847),\quad(134589843,144781686).
\]
For each pair numbered \(i=0,1,2\), put its two banks on the opposite heads \(4He_i,-4He_i\) in the last three coordinates, where
\[
H=I_3-\tfrac23\mathbf 1\mathbf 1^\top.
\]
The Householder matrix \(H\) is orthogonal. Each head has coordinates of absolute values \(4/3,8/3,8/3\), and the ordinary 36 entries are \(\pm2\) according to the word's bits. The resulting squared norm is 160.

Direct enumeration of all 65,536 codewords gives Hamming distance at least 10 within a bank, exactly 6 as the minimum for each of the three opposite-head bank pairs, and exactly 8 as the minimum for each other pair. Pairwise head inner products are \(16,-16,0\) respectively. All three combinations give maximal total inner product \(144-8d+\langle h,h'\rangle=80\). Thus the dense component is legal after normalization.

The labels arise from one affine three-dimensional binary subspace of the quotient: there is one distinguished displacement of distance six (it pairs all labels into antipodal-head partners), and all other nonzero displacements have distance eight. Selecting three of the four pairs supplies the six 39D banks. The verifier confirms literal representatives rather than relying on how they were discovered.

## Sparse stock and interface

Use the 3,424 weight-eight supports of [Lin](https://arxiv.org/abs/2611.03682) (CC BY 4.0), as modified by the same seven support replacements in the pinned predecessor. Use all 128 even sign vectors on each support, with entry magnitudes 2. Reuse the predecessor's 64 stars and 2,908 roots. In this normalization a star has one entry of magnitude 2 and four of magnitude 1, and a root two entries of magnitude 2. The verifier checks support weights and intersections, roots and stars, and the compatibility of full signed octads with all roots and stars. Every previous forced deletion was at the old dense interface and is no longer necessary.

An octad with 0, 1, 2, or 3 head coordinates has an absolute inner product against any new dense row at most \(32,100/3,104/3,100/3\) respectively. The maximum \(104/3\) is strictly below \(\sqrt{160\cdot32}/2\). For stars and roots the loose bounds \(16\) and \(32/3\) respectively are strictly below \(\sqrt{160\cdot 8}/2\). This argument does not depend on the particular assignment of the three head positions to physical axes.

## Reproduce

With Node.js and no external libraries:
```sh
node verify.cjs [path/to/dim39-qr-body-parity-783484]
```
The default is the neighboring predecessor directory. The verifier uses only `base_certificate.json` and `supports_3424.txt.gz` from the [immutable predecessor](https://github.com/alexlegeartis/KissingNumbers/tree/e39d92e8477196b24575cb03e4de2dd29a912656/verifications/improved/dim39-qr-body-parity-783484) and checks their SHA-256 digests. Expected: dense `393216`, octads `438272`, roots `2908`, stars `64`, total `834460`.
