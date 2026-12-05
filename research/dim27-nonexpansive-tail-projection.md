# A cap for nonexpansive tail-only reductions from 28D to 27D

**Scope.** Fix the [certified 223,528-point 28D stock](../verifications/improved/dim28-takhanov-root-exchange), with raw squared norms 128. Keep its first 24 coordinates, apply any real linear map $T:\mathbb R^4\to\mathbb R^3$ of operator norm at most one to the last four coordinates, and normalize the nonzero images. Every kissing subset then has at most **202,392** points, below the [210,108 comparator](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). This is not an upper bound on the 27D kissing number.

Use the independently verified [midpoint and equator certificate](dim26-all-tail-plane-projections-20261202.md) for exactly this stock. It has 25,600 disjoint pairs $(b,t),(b,-t)$ with $\|t\|^2=32$, in twelve direction banks, each containing at most 2,144 pairs. In each bank, 1,400 of the pairs have a matched equator point with raw dot product 64 to both endpoints; all matched points are distinct and disjoint from all pair endpoints.

The integer tails of squared length 32 have precisely two coordinates of magnitude 4: if a coordinate has magnitude 5, the remaining squared sum 7 is impossible in three integer squares, while with one 4 the remaining squared sum 16 is impossible using three entries from 0, 1, 4, 9; with none, either all four squares are 9, giving 36, or the sum is at most 31. The twelve lines therefore have directions $e_i\pm e_j$. The equality subspace of $T$ is $\ker(I-T^\mathsf{T}T)$, of dimension at most three. A hyperplane with normal $n\ne0$ contains at most six lines: if there are $z$ zero entries and the equal nonzero absolute-value groups have sizes $m_i$, the count is $2\binom{z}{2}+\sum_i\binom{m_i}{2}\le6$.

A contracted tail loses squared length $\delta>0$. A midpoint pair then has dot product $64+\delta$ at common squared norm $128-\delta$, so at least one endpoint must be deleted. Each matched equator point also conflicts with both endpoints, since their dot products stay 64 and only their norms decrease. Each matched triangle forces one additional deletion. These deletions add by disjointness; they remain valid if coincident images are identified rather than explicitly deleted.

```text
preserved pairs ≤ 6 × 2,144
forced deletions ≥ (25,600 − 6 × 2,144) + 6 × 1,400 = 21,136
survivors ≤ 223,528 − 21,136 = 202,392
```

This does not restrict expanding tail maps, transformations mixing body and tail, or new stocks. A particular integer merge $T(z)=(z_i\pm z_j,z_k,z_l)$ preserves tail lengths on ten banks, contracts one and expands one. It is outside the result; no large compatible subset is asserted.
