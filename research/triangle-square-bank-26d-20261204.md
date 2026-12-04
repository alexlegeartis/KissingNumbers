# 26D: a whole bank of contact-triangle squares and its exact owner price

4 December 2026. **No new kissing-number lower bound.** This is a whole-bank ceiling for a specific construction, not a bound for unrestricted 26D. It extends the earlier finite single-packet panel in [negative-results-20261130.md](negative-results-20261130.md#26d-four-axial-lifts-over-a-contact-triangle-centroid). The live target is to strictly exceed Takhanov's 201,212 in [version 0.2](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2); our independently checked noncongruent [tie](dim26-noncongruent-201212-20261130/) has the same size, not a higher lower bound.

## Packet and whole-bank ceiling

Use unit Leech roots. For each three-element set {u,x,y} of mutually contacting roots (all pairwise inner products 1/2), write S=u+x+y. Use four unit points with body S/sqrt(12) and tails at the vertices of any square of circumradius 1/sqrt(2) in the two transverse coordinates. Every packet may have its own square orientation. Its four points are mutually legal. A Leech root v conflicts exactly when v is one of its three owners: S·v=2 for an owner, while S·v≤3/2 for every other root.

For any two planar square frames, the largest cross-tail dot product is at least 1/(2sqrt(2)). Hence any compatible pair of packets has S·S'/6 ≤ 1−1/sqrt(2), which tightens to 7/24 because Leech root products are multiples of 1/4. The number of packets is at most 2,481. To see it, in dimension 24 use
`f(t)=(t−7/24)(t+3/8)^2(t+1/20)^2`.
Its normalized Gegenbauer coefficients in order 0 to 5 are
`14257/23961600, 14991/1164800, 444889/6451200, 33511/124800, 7705/17472, 115/168`.
All are positive, and f≤0 for t≤7/24. Exact summation gives f(1)/f_0=35378343/14257<2482. The coefficients can be replayed via P_0=1, P_1=t and `(k+22)P_(k+1)=(2k+22)tP_k−kP_(k−1)`.

No two retained packets can share an owner. Indeed, relative to a shared owner both S and S' have axial projection 2, and each has perpendicular norm sqrt(2), so S·S'≥2, incompatible with S·S'≤7/4. Thus a standalone bank of any square orientations over a partial Leech equator, even with all six possible pure poles given for free, has at most 196560+2481+6=199047 points.

## Mixing with Takhanov's fixed midpoint bank

A reference midpoint pair for endpoint roots {u,v} has body (u+v)/2 and opposite tails of norm 1/2. If a new triangle shares u, then at least one of the new square's tails has dot at least 1/4 with either prescribed midpoint tail. Meanwhile S·u=2 and S·v≥1−sqrt(3/2), using the axial and transverse parts relative to u. Thus
`S·(u+v) ≥ 3−sqrt(3/2) > sqrt(3)`.
The last inequality follows from 15²>216 by squaring positive sides. The body contribution exceeds 1/4. Therefore **both** old midpoint rows must go, independent of both phase angles. An already omitted midpoint endpoint is not a free triangle owner.

Keep the reference nonmidpoint rows fixed. Suppose there are k new square packets, s of their distinct owner roots in the reference midpoint endpoint set, and q owners among the 64 omitted roots outside that set. Let R be the number of fully deleted midpoint pairs, and r the number of restored midpoint endpoints. Each endpoint lies on exactly two midpoint pairs (the four- and eight-cycles in [the archived exact replay](whole-midpoint-cycles-26d/verify.mjs)). Every endpoint counted by s or r forces both incident pairs to go, and the two endpoint sets are disjoint. Thus R≥s+r and the net change compared to 201,212 is at most
`4k−(3k−s−q)−2R+r ≤ k−s+q−r`.
This holds for simultaneous insertions, arbitrary square phases, arbitrary old midpoint deletions, and all compatible equator restorations. It does not account for additional cross-body conflicts, so a positive value is only necessary. A search that uses only already deleted midpoint endpoints cannot gain. A viable mixed bank must use owners off those cycles, exploit some of the 64 guard-paid roots, or change the midpoint/guard geometry. No claim concerns nonsquare packets or general 26D codes.
