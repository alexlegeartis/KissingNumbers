# Orthant restrictions on the five-dimensional replacement block

[Typeset proof](capped_kissing_code.pdf) · [LaTeX source](capped_kissing_code.tex)

Takhanov’s four 26-point blocks in dimension 26 use the same subproblem. Find a unit code in five dimensions with every coordinate of magnitude at most 1/2 and every off-diagonal inner product at most 1/2. A 27-point solution would raise his construction by four points when repeated on all four supports. This checker evaluates necessary conditions for such a solution over real coordinates.

**The computed maximum is exactly 26.** The exact search excludes every 27-point sign pattern. Takhanov’s published rational rows attain 26. Equivalently, a five-dimensional kissing configuration containing the ten vertices of a regular cross-polytope has maximum cardinality 36. After an orthogonal change of basis the ten vertices are `±e[j]`, and compatibility with them is exactly the coordinate cap on every other row.

The full replay in `verified.txt` excludes all 131 symmetry classes in 35,025 search-tree nodes. Propagation and the probes used at a node perform additional exact pair tests. The default budget of 30,000 nodes per class exceeds the largest tree of 12,591 nodes. Three explicitly listed classes use a different split order; one of these also uses grid denominator 64. Both grids cover every real interval by closed boxes.

## Sign words and the starting intervals

Write each magnitude as `a[j]/2`, so `0 ≤ a[j] ≤ 1` and `sum a[j]^2 = 4`. Hence `sum a[j] ≥ 4`. In a common sign orthant, `a[j]*b[j] ≥ a[j]+b[j]−1` gives an unscaled dot product at least 3. Feasibility requires the unscaled product to be at most 2. Thus assign arbitrary signs to zero coordinates and take at most one point per sign word. A code of 27 leaves precisely five vertices out of the 32. A larger code would contain such a subset. Coordinate permutations and independent sign changes reduce the 201,376 five-hole sets to 131 orbits.

Set `e[j] = 1−a[j]^2`. The deficits are nonnegative and sum to 1. When the orthant differing in coordinate `i` is also occupied, `e[i] ≤ 1/2`. To see this, fix the first row and minimize its product against a row in the adjacent orthant. The mismatched magnitude of the second row can be raised to 1, reducing matching magnitudes until its norm is restored. The four matching squared magnitudes must now sum to 3. The positive weighted sum of their square roots is concave, so its minimum over the sliced cube occurs at a vertex, with three ones and one zero. The initial raw product is therefore at least the sum of the three smallest matching magnitudes of the first row, minus `a[i]`. These three have total squared magnitude at least `3−a[i]^2`, since the omitted fourth magnitude is at most 1. Their sum is at least `2+sqrt(1−a[i]^2)`, again by concavity on the sliced cube. If `a[i] < 1/sqrt(2)`, the product exceeds 2. This proves the claimed bound, including the case of arbitrarily assigned signs at zero.

## The pair exclusion

Represent a deficit box with rational endpoints on the chosen grid, and intersect each row with the hyperplane `sum e[j]=1`. For two sign words differing in `h=1` or `2` positions, denote the mismatches by `N` and the matching positions by `P`. The raw dot product is

```
sum_{j in P} sqrt((1−e[j])*(1−f[j])) − sum_{j in N} sqrt((1−e[j])*(1−f[j])).
```

In minimizing this expression, both rows can separately minimize their total deficit on `N`. A decrease on a mismatching coordinate accompanied by the same increase on a matching coordinate weakly decreases the objective for every fixed partner. The least feasible total on `N` for each box is `max(sum lower[N], 1−sum upper[P])`. At those two totals the mismatch and match domains are independent.

On the matching positions the geometric mean of two nonnegative variables is jointly concave. The sum of the matching terms is therefore jointly concave on the product of two sliced boxes. Its minimum is attained at a pair of vertices of those slices. At a slice vertex all but at most one coordinate are at endpoints. The verifier enumerates the free coordinate and both endpoints for every other coordinate. If every coordinate is an endpoint, representing it with the first free-coordinate index suffices. This argument allows arbitrary real amplitudes within every box.

On the mismatching positions the Cauchy–Schwarz bound is exact for `h=1`. For `h=2` both magnitude pairs lie on circles, each in a closed arc of the first quadrant. If the angular intervals overlap, Cauchy–Schwarz gives the maximum. Otherwise the closest two endpoints maximize the product. The verifier compares squared first-coordinate fractions with integer cross-products to choose the endpoints. Every square root used to bound a positive product is rounded down using an integer-square test. Every subtracted upper bound is rounded up. For `h≥3`, the at most two matching coordinates give a raw product at most 2, so no additional restriction is needed.

## Verification

Take `version2/certificates/data/d26_blocks.json` from [Takhanov’s pinned release](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2). The driver checks the file hash. It uses the 26 rational rows as a positive control for exact norms, pair products, coordinate caps and interval propagation on the tightest grid boxes containing those rows.

```
g++ -O3 -std=c++17 check.cpp -o check
python3 replay.py /path/to/d26_blocks.json
```

A proven-incompatible pair of boxes rules out its entire Cartesian product. Propagation trims a prefix or suffix only after the pair bound has excluded it. Branches divide a closed interval into two closed intervals whose union is the original interval. The checker returns `excluded` only when every remaining branch has been eliminated. It prints `open` for the node limit and for a surviving terminal box. A terminal box alone supplies no feasible code. Node counts are local to the specified choice of branching and node budget. This test constrains the five-dimensional replacement template. A different 26D packing can use other blocks, other coordinate caps, or different external points.
