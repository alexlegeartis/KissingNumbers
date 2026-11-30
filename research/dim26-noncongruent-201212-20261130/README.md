# A noncongruent equal-size configuration of 201,212 kissing points in R²⁶

**This matches Rustem Takhanov's 201,212-point reference; it does not improve the record.** The configuration is not isometric to the pinned reference: it has exactly **640 more pairs at contact angle 60°**, although its antipodal count and second-moment frame are unchanged.

The patch was found in the 30 November 2026, 04:00 UTC construction round at approximately 04:13 UTC and independently verified at 04:20 UTC. The original code, the donors and the Leech root recipe are attributed below. This is a distinct configuration, not a claim of priority for the shared layers or for the count.

## Literal construction

Use Takhanov's [26D Version 2 exact certificate](https://github.com/k-nic/KissingNumbers/blob/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d26_certificate.npz) as the reference. Its raw coordinates have squared norm 128, with dot products of distinct points at most 64 after dividing by any denominators. Keep all 192,080 retained Leech-shell sites of the given reference, all 104 rational entries, and all 8,832 integer midpoint entries.

The attached witness removes 132 indexed integer rows that are not midpoint rows, and replaces them by 132 entries from one literal transverse sheet of Takhanov's [27D Version 1 certificate](https://github.com/k-nic/KissingNumbers/blob/77f0860bf93a745140e6e25481d3f60773b11441/version1/certificates/data/d27_certificate.npz). Coordinates and indices are zero-based. The new rows have source coordinate 24 equal to zero; keep source coordinates 0–23 and replace the tail by the negative of coordinate 25 and coordinate 26. No source midpoint row is used in this replacement. Sixty-eight rows cancel against literally identical removed rows, leaving **64 changed directions**. The patch construction used a bipartite minimum-cut selection that charged the two original Leech endpoints only once per deletion; verification of this patch does not require the search or an optimizer.

## Certificate of geometric distinction

The unchanged points have exactly the same pair angles in the two codes. Among unordered pairs with at least one endpoint from the removed or added rows, the raw dot product 64 occurs **56,576** times before and **57,216** times after. The replay counts pairs with unchanged integral sites, among the changed entries, and with fixed rational sites (testing numerator dot =64 times the exact denominator). Both codes have 201,212 points. The difference of 640 tangent pairs is invariant under every orthogonal map, so no such map relates the codes.

Download the two original NPZ inputs from the links above and run:

    python -B research/dim26-noncongruent-201212-20261130/verify.py /path/to/d26_certificate.npz /path/to/d27_certificate.npz

The replay authenticates both immutable Git blobs, reconstructs the Leech shell, checks every changed pair using unrounded integer arithmetic, and compares the tangent pair counts. The unchanged parts are the pinned certified source; we do not re-enumerate every pair of that source. This folder does not redistribute the two original NPZ inputs.
