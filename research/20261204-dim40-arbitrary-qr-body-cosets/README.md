# 40D: optimal full-coset layer for the fixed QR48 body code, with arbitrary translates

4 December 2026. **No new lower bound.** The previous [equal-amplitude test](../negative-results-20261130.md#40d-a-different-choice-of-whole-fibres-on-the-fixed-qr48-cut-cannot-improve-the-dense-layer) searched fibres from the QR48 mother code itself. This test instead allows *every arbitrary binary translate* of its dimension-16 shortened body (K) in the full 40-dimensional binary cube, including translates not coming from *any* word of the mother code. Still at most nine complete banks can coexist. It also excludes inserting even one new flat signed vector into Carder's unchanged configuration. Partial cosets and varying magnitudes are not covered.

## Exact quotient and counts

Generate the extended QR48 binary code using translates of residues modulo 47, with a parity extension. Shorten at positions 0–7 and delete those coordinates, giving (K). The quotient (\mathbb F_2^{40}/K) has dimension 24 and can use the parity-check syndrome of the padded 48-bit word with zero prefix. The 40 coordinate syndromes generate the whole quotient (verified by exact rank, and the QR code has no dual word supported entirely in the prefix). Define (d(s)) as the minimum Hamming weight among patterns of syndrome (s) on the last 40 coordinates. Each complete dense bank is a coset of (K). Within a bank its distance is at least 12; different banks of syndromes (s,t) coexist if and only if (d(s+t)\ge10).

We compute (d) exactly on all (2^{24}) syndromes. Initially only zero has distance 0. For each of the 40 columns (c), update both values in every disjoint pair \((s,s+c)\) with the choices to use that column at cost 1 or not use it. Induction over columns gives the minimum physical Hamming weight. Counts at distances 0 through 11 are respectively
```
1 40 780 9880 91390 658008 3238237 7231427 5057842 489245 358 8
```

Translate any proposed whole-bank set so it contains zero. Only 366 remaining syndrome vertices meet the required distance from zero; their graph has 3,639 edges. Complete clique enumeration gives maximum eight in this graph, so nine banks in total, realized by the known zero and eight unit prefix fibres. Max flat whole-bank count is (9·65,536=589,824) before the sparse layers. This is not an upper bound on binary A(40,10) or the kissing number.

## Single-vector insertion into Carder's code

The original nine complete 40D fibres, prior to deleting all-plus, have covering radius 9. There are exactly 28 syndromes at distance 9, the two-bit prefix combinations, and none farther. Every sign point outside them has some dense conflict at signed Hamming distance at most 9, unless already identical to an incumbent.

More precisely, count which of the nine fibres are within radius 9 of a syndrome. A single conflicting fibre is possible only for the eight nonzero seed syndromes themselves, or for the zero seed and its forty individual retained-coordinate offsets. Thus after the single all-plus site is removed, an additional flat sign vector can only be all-plus or a single-coordinate flip of it. For the latter, in the zero fibre its conflicting vector must be the deleted zero: each syndrome offset has a unique error word of weight ≤9 (the corresponding unit vector), because all nonzero words of (K) have weight at least 12. None of those 41 possibilities coexist with even one original sharp daughter: at daughter hot i the raw product is (39-a), (39+a), or (37-a), according to the zero/same/different flipped-coordinate case, with (a=\sqrt{41}-2). All exceed (\sqrt{40(39+a^2)}/2). So retaining even one daughter rules out every new flat vector in the unchanged stock. Discarding all daughters would add at most one of the 41 flat directions, since their Hamming distances are all at most two.

Run `node verify.cjs` (roughly 16 MiB for the distance array). The algorithm does not download the data or search with floating point.
