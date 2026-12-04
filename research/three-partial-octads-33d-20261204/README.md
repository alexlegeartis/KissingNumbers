# No improving three-support partial-octad trade in Carder's 33D witness

4 December 2026. **Scoped no-gain certificate.** The reference is Philip Carder's
[370,588-point 33D witness](https://doi.org/10.5281/zenodo.24707886), from the
[unaltered offline certificate](../carder/zenodo-24707886/kissing-33-370588-certificate.txt).
Keep the 131,072 dense rays, all 1,837 *complete* octad sign banks and the
non-octad explicit rays fixed. On any at most three *other* supports, allow
arbitrary subsets of the signed octads of squared norm 32. This includes entirely
new supports, mixed parities, and changing a signed bank to the empty set.
Every unchanged partial octad bank stays exactly as in the pinned witness.
No such exchange improves the count.

## Proof and replay

1. Different supports sharing at least five coordinates with a complete
   octad cannot be added: the existing complete parity bank can align the
   common signs and adjust an unused coordinate. An identical support is
   already complete, and any opposite-parity new point conflicts at Hamming
   distance one. An index of all occupied five-subsets leaves exactly 216
   eligible supports, including the 33 existing partial banks (2,224 rays).
2. On one support the available signings form the induced subgraph of an
   8-cube whose edges are conflicts. Its maximum independent size is exactly
   vertex count minus bipartite maximum matching. With all other banks fixed,
   this gives the original count on each of the 216 possible supports.
3. For any two different supports with intersection size s≥5, a shared sign
   pattern can be used on at most one support. Each corresponding private
   cube fibre contributes at most 2^(7−s) rays, so both banks together are
   capped at 128. Refine the cap with choices still compatible with the
   unchanged rays. In the two remaining cases the old count is 96. One side
   has at most two available rays per fibre. The other side has four, with
   identical private patterns in each pair of fibres obtained by one
   specified shared-bit flip; those private matches are conflicts. Thus each
   paired block of fibres has capacity at most six and all sixteen pairs
   together at most 96.
4. Only triples whose overlap≥5 graph is connected matter; disconnected
   exchanges are independent sums of smaller ones. After the cheap
   cardinality and individual-cube bounds, 416 triples require a joint
   check, **including** cases where one component has no available ray
   and its old bank can be deleted. Partition available signs by the sign
   pattern on all common coordinates, ignore the edges between different
   patterns, and find the exact maxima inside each group using clique
   search with a greedy-colouring upper certificate. Only one triple
   needs edges between groups. Its current counts are 44, 64 and 84, for
   192 total; pairing fibres that differ at one common bit yields an
   exact upper cap of 192.

From the repo root, with Node.js 18+:

```sh
node research/three-partial-octads-33d-20261204/verify.cjs research/carder/zenodo-24707886/kissing-33-370588-certificate.txt
```

The checker pins SHA-256 and uses exact integer and finite graph operations.
It is an exclusion of this fixed-stock class, not an upper bound on the
kissing number. A viable fixed-stock signed trade must involve at least four
connected partial supports, or change the complete stock or non-octad rays.
No record table was changed.
