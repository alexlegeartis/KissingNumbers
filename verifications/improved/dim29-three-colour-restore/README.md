# 232,248 kissing points in dimension 29

This gives **four more** points than the [232,244-point witness](../dim29-four-body-restore/) and **18 more** than [Rustem Takhanov's 232,230-point v0.2 witness](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2). It extends his Leech-midpoint scaffold, retaining all 164,362 equatorial Leech points and all 2,963 auxiliary points.

## One coupled three-colour exchange

Write a paired midpoint fibre as `(b, ±t)` with ordinary squared norm 96 and tail squared norm 32. The three tail lines here have representatives `A=(0,4,0,-4,0)`, `B=(4,0,0,0,-4)` and `C=(4,0,0,0,4)`. They are pairwise orthogonal. For two such fibres, body dot greater than 32 forbids sharing a colour, and body dot greater than 64 forbids even distinct colours.

Two absent midpoint bodies have mutual dot 32 and can both use colour A. Individually forcing them into the old A/B two-colour swap is not required: we solve the two placement constraints simultaneously, letting each moved body choose among all three colours and honouring both the existing exterior guard and every changed pair. The resulting exchange recolours **ten** old antipodal fibres and inserts **two** new ones. The two new bodies are blocked by the same two old A fibres, and those two blockers are sent to different orthogonal colours B and C. The literal [20 removals and 24 additions](edits.json) are the certificate; no colouring implementation or optimality assumption is required for replay.

## Exact replay

Build `coordinates29_232244.npz` using the [predecessor replay chain](../dim29-four-body-restore/#exact-replay), starting with [Takhanov's original coordinates](https://github.com/k-nic/KissingNumbers/blob/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d29_coordinates.npz). The original archive SHA-256 is `66a515c03aff33122f4eb06920a9b7f6d13728aefb4e3bead12be80c7cf91c71`; the immediate predecessor's canonical SHA-256 is `535725b88ca163f30194802929e58046e940ad041932341abf0beab5ce91cffa`.

```sh
python verifications/improved/dim29-three-colour-restore/verify.py \
  coordinates29_232244.npz --output coordinates29_232248.npz
```

The verifier checks that all 20 omitted rows occur, that each new row has squared norm 128, and directly checks all 5,573,376 changed–retained and 276 changed–changed pairs in signed integer arithmetic. Both maximum inner products are exactly 64. The remaining 232,224 rows inherit their pair constraints from the identified predecessor. The final canonical SHA-256, on lexicographically sorted little-endian int16 rows, is `d6f3754adc286769336958904d2fd3f1d8e4d735b13cbda12ad1718cae1836ed`.
