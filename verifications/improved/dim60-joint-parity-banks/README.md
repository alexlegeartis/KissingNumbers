# 60D: joint parity rephasing of the affine D4 fold

**86,423,592** kissing points in dimension 60, **+3,569,664 (+4.308%)** over the independently verified project predecessor of **82,853,928**. Rebuild the sign phases of affected sparse banks, keeping the exact population at every one of the 13,029 existing support masks. Add **1,813** support masks: **1,733** full banks of 2,048 and **80** shortened banks of 256. The verifier finds 5,012 changed old unshortened affine chart definitions, so this is not a geometric superset of the predecessor. All dense rows, four-site rows and coordinate poles stay at their original positions and counts. The external attributed context is [Kamenetsky (2026), arXiv:2611.01906v1, Table 3](https://arxiv.org/html/2611.01906v1#S6), 57,573,374. This is a verified lower bound, not a proof of optimality or worldwide priority.

## The support and sign construction

Retain the same physical sparse map as the [affine D4 fold](../dim60-d4-affine-cube-fold/). Four marked sites F=(0,20,41,61) are absent from every sparse support. Sites P=(3,23,42,62) transfer isometrically to the new four axes and all 56 ordinary coordinates are unchanged. On each weight-16 support use ±1 magnitudes on that support and normalize by 4. The full sign bank is an affine binary extended Hamming [16,11,4] code of odd overall parity. If the support meets P in exactly three sites, keep only its signs positive on all three; those independent constraints reduce the count to 256. Find the first new masks by affine translation of earlier auxiliary supports. Then enlarge the candidate pool using weight-16 words in the binary orthogonal complement of the dense span after puncturing it on F, restoring those four coordinates as zeros. The two later waves contributed 958 masks using this broader pool. The verifier checks weight, uniqueness and parity orthogonality of every new support against all 102 independent-or-redundant generators of the actual dense parent.

A pair of distinct supports needs no constraint when their intersection has size at most eight. Above eight the verifier finds only sizes nine and ten. Give each such pair one weight-eight check in its intersection and require opposite sign parities on that check in the two banks. At least one sign then differs, giving raw dot at most 10−2=8, exactly the angle limit. The 3,112 original historical signed guards and the ten extra guards of the [last affine-translate extension](../dim60-affine-translate-banks/) remain unchanged as equations, not merely as counts. The new witness supplies all other 6,716 checks. The verifier independently enumerates all support pairs and confirms exactly these 9,838 guarded overlaps.

## Why more banks can be added without paying in point count

Don't freeze the arbitrary completion of a bank's previous required check rows. Excluding its all-one check, let the r independent required check rows partition the sixteen support positions by their r-bit evaluation column. Our feasibility invariant is that every linear combination of required check rows has weight eight except zero and the all-one row, with consistent affine phases. Character orthogonality makes the column classes equal, size 16/2^r. A new parity mask already in the check space only constrains its old phase. Otherwise it can be added precisely when it cuts every old column class in half. This is equivalent to requiring that all translated sums of the new mask with the old check rows again have weight eight. Thus one can choose a shared eight-face while changing earlier arbitrary completion and retaining all bank counts.

After all requirements, assign the remaining four-bit labels in coordinate order inside each class, giving all columns (1,a), a in F2^4. Set zero phase on the added rows. The resulting five equations are independent, leave 2,048 signs and forbid one-, two-, and three-site differences (first check detects odd sums, remaining labels distinguish two columns). The dual has no nonzero row supported on three marked sites, so the three-mark restriction leaves exactly 256 signs in every such bank. The checker reconstructs all completed charts and validates all literal parity requirements against them.

As in the predecessor, the new support is orthogonal to the binary dense parent, whereas the sparse sign bank has odd overall parity. The exact 33 tag/subset angle gates confirm that any potentially excessive dense–sparse product has appropriately aligned coefficients and the forced mismatch lowers it sufficiently. The four-site stock and coordinate poles give raw dot limits four and one respectively. No descriptor of the computational search or numerical optimization is part of the proof.

## Replay

From the repository root, run the complete replay with Python and Node.js:

```sh
python verifications/improved/dim60-joint-parity-banks/verify.py
```

The joint-phase step alone is:

```sh
node verifications/improved/dim60-joint-parity-banks/verify.mjs .
```
Optionally give the witness path as the second argument. The three inherited generator/guard source bytes are SHA256-pinned, and the 82,853,928 predecessor witness is pinned by its Git blob identity. The latter fixes the predecessor ordering and its ten extra parity equations. Paths are explicit in the source. The new witness data are small and literal: the JSON contains a base64 payload of each new support's six-byte little-endian combinadic rank among the weight-16 subsets of the sixty allowed sites, followed by a guard-count byte. Each guard has a two-byte little-endian earlier-support index with the new-side phase bit at bit 15, then one byte naming the omitted site (for overlap nine) or omitted pair (for overlap ten) in the sorted common coordinates. In the pair case indices a<b have code b(b−1)/2+a. The remaining eight common sites are the check. All IDs and masks are reconstructed and checked, and every byte must be consumed. The code does not trust a solver or floating-point comparison.

