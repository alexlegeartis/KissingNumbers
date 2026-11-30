# Four pure heads are optimal on the frozen 43D body

The certified 2,921,074-point code consists of a body of 2,921,070 points with nonzero body coordinate and four zero-body (“pure-head”) points. Keeping the entire body fixed, **at most four pure-head points can coexist**, even if all four current heads are removed and chosen afresh. The existing four witness the maximum. This is not an upper bound on arbitrary 43D kissing codes, nor on adding points with nonzero body coordinate.

The body is the nonzero-body part of the [published affine witness](../../verifications/improved/dim41-43-affine-sections/configuration_43.npz), blob `2f87927b7003c03b53a377f258072dc762f17fa4`; the fourth pure point was added in [the verified 2,921,074 extension](../../verifications/improved/dim43-affine-pure-extension/). Body blocks contribute their exactly shared three-dimensional head projection and squared norm. Projected constraints whose maximum possible dot is at most one half are immaterial. The upper check uses 95 unique remaining necessary inequalities on the pure unit directions. The lower check compares the four explicit pure directions to every body projection and to each other.

Every pure direction in the three-dimensional head space can be scaled to a ray meeting a cube face. The checker bisects each face box dyadically and certifies either that one original body cap excludes it, or that the entire box is in one of five specified spherical caps of cosine threshold 47/50. This uses exact minimum linear products and an upper bound on the ray norm. Two feasible directions in a common cap would have mutual dot product greater than 2(47/50)²−1>1/2. Exact pair-box subdivision proves that two of the assigned regions (the second and fourth) also cannot coexist: each surviving pair of boxes has dot strictly greater than one half, after normalizing. Thus even occupying one point from each of five caps is impossible. No uncovered face box or unresolved pair was accepted.

Run from the repository root:
```sh
node research/dim43-frozen-body-pure-maximum-20261130/verify.cjs verifications/improved/dim41-43-affine-sections/configuration_43.npz
```
The exact pinned replay checks all six faces with 1917 splits, maximum depth 11, and 4017 excluded boxes. The assigned leaf counts are 92, 431, 201, 872 and 144. The pair proof uses 1147 deeper splits, reaching depth 9, no unresolved pair. The existing certificate remains unchanged. To improve 43D, this branch must now either modify at least one body point or introduce an additional nonzero-body direction.
