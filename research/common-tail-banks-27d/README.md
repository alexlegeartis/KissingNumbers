# 27D: a common-radius bank with shared tail directions cannot reach Takhanov

With the 196,560 Leech equatorial points as the only fixed stock, consider a single new layer in R^24 ⊕ R^3, of the form (sqrt(t) b,sqrt(1−t) d), where b,d are unit vectors, the head parameter t is the same for all points, and there are m≥2 distinct tail choices. It includes arbitrary sub-banks of a Cartesian product, provided at least one head uses all m tail choices. No restriction on the orientations or arithmetic of heads or tails, no requirement that the complete layer actually coexist with the Leech equator. The knot is the shared tail alphabet, not any particular position per owner.

One complete head forces all pairs of tails to have inner product ≤(1/2−t)/(1−t). Applying the simplex bound to their sum gives t≤(m+1)/(2m). Each fixed-tail slice is then independently a 24D spherical code at maximum inner product ≤1−1/(2t)≤1/(m+1). This means one may delete arbitrary head occurrences on other tail slices without defeating the bound.

For m=2,3,4, the companion exact replay provides simple Delsarte polynomials f=(x−1/(m+1)) h(x)^2 using normalized Gegenbauer in dimension 24. All Gegenbauer coefficients are nonnegative and the constant positive. The exact values f(1)/f_0 respectively are 128000000/22251<5753, 13500/11<1228, and 48000000/75733<634. This gives at most 11504,3681,2532 points in the layer respectively. See the [spherical-code LP proof in §2 of Cohn–Zhao](https://arxiv.org/abs/1212.5966); no external numerical LP comparison is used.

For m≥5, the complete head's mutual tail cosines cannot all be negative (Rankin simplex bound in R^3), hence t≤1/2. The 24D fixed-tail slices then have pairwise nonpositive cosines, hence at most 48 points by Rankin's orthoplex bound. The m tail cosines are at most 1/2, so disjoint spherical caps of half-angle 30 degrees give m≤floor(2/(1−sqrt(3)/2))=14. This gives at most 672 points. Degenerate t=0 yields only tails and t=1 has no actual distinct tail addition.

Thus the maximum across all these single layers is at most 11504, for a combined count ≤208064, below Takhanov's 210108 by 2044. This does not rule out unions at different t, owner-specific orientations, a tail alphabet for which no owner uses all directions, or replacing part of the Leech shell. Do not re-run simple common-tail Cartesian products in 27D. No record changed.

Replay: `node research/common-tail-banks-27d/verify.mjs`.
