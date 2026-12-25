# Two exact limits on signed octad exchanges in 40 dimensions

The comparison is S. Ma's [1,212,400-point configuration](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing)
in the [25 December 2026 table](../../common/cohn_20261225.json).
These are restricted optimality results. The lower bound stays unchanged.

* **Fixed stars.** There are six choices of 2,080 full supports out of 3,965 such that retaining any one choice and all 40 stars caps the entire signed octad layer at **553,600 points**. One may change every other octad, including its signs. The comparison configuration attains the cap.
* **Paired coordinates.** Ignoring the stars and all other layers, a particular family of 252 supports admits at most **13,824 points** if the internal projections defined below are saturated. This is attained. In this model, improving the count requires leaving at least one internal projection unsaturated.

The first proof uses a weighted cover of five-subsets. The second uses a finite enumeration of signs on four pairs of coordinates. Neither argument bounds the unrestricted kissing number in dimension 40.

## Reproduce

From this directory, with a C++20 compiler, run the following commands. The checker uses one thread, the standard library and the eight small cover files. It does not need a solver, a network connection or the original point archive.

```sh
g++ -std=c++20 -O3 -Wall -Wextra verify.cpp -o /tmp/check40
/tmp/check40 > /tmp/check40.out
diff -u expected.txt /tmp/check40.out
```

The source of the support patterns was `witnesses/d40.npz` at the commit linked above, SHA-256 `d81944e757a06983d7b34e2294327a75921b468180d119de96f7527140a0ebd1`.
The checker builds an attaining sparse configuration from explicit orbit representatives and sign rules. It does not assume the comparison count to prove either upper bound.

## Normalization and control

Divide sparse coordinates by two. All sparse points have squared norm 8 and distinct points must have dot product at most 4.

| Type | Coordinates up to signs and permutation | Count |
|---|---|---:|
| Octads | eight units | 3,965 × 128 + 720 × 64 = 553,600 |
| Stars | one 2 and four units | 40 × 16 = 640 |
| Roots | two 2s | 700 × 4 = 2,800 |

For each full octad take one parity class of signs. In the source archive, all 2,240 full supports in the first 20 seed orbits have even parity. Eight signs of one parity give 128 points with mutual Hamming distance at least two. The other signed octads come from the five paired families below. Supports meeting in at most four coordinates are automatically compatible. The checker tests these intersections between families and with the remaining 3,785 full supports.

Label coordinates `8b + j` with block `b` in 0 through 4 and label `j` in 0 through 7. A star centred at `8b + j` uses label `mate[j]` in the other four blocks, where `mate = (6,3,5,1,7,2,0,4)`. Use both centre signs and even parity on the four leaves. Delete the four roots on every centre-leaf edge. There are 80 such unordered edges. The checker tests the star intersections and the absolute bounds against all supports of the control. Within a star the sign rule gives the required distance. A surviving root meets a star in the centre alone or in at most two leaves, and meets an octad in at most two axes.

Ma's dense layer has 655,360 points with 32 entries of magnitude one and eight zeros before rescaling. Every sparse point above has absolute coordinate sum at most eight, so in the original scale its dot product against a dense point is at most 16. The checker concerns the sparse layer. It does not reverify distances within Ma's dense layer.

## Five-subset covers

A fixed full support rules out any **different** support sharing at least five axes. At most seven signs need to be matched, so there is always a free sign to make the specified parity. The fixed support itself is full by the distance condition. A fixed star rules out a support containing its centre and **exactly three** leaves. The fourth leaf sign is free to enforce parity. With four shared leaves the opposite parity can avoid a conflict, so the six main checks retain these candidates.

Fix a five-subset and the signs on it. If $m$ points realize this pattern, deleting the five entries leaves vectors of squared norm 3 and pairwise dot product at most $-1$. The squared norm of their sum is at most $3m-m(m-1)$. Thus $m\le4$, even when their remaining coordinates overlap. Summing over the 32 sign patterns gives **128 points per five-subset**.

The code numbers coordinates from the low bit of each hexadecimal mask. A simultaneous label permutation on all five blocks and a cyclic block shift generate each orbit. The two permutations in `generators` generate 24 label permutations. These and the five shifts suffice to expand the certificates.

Keep all full supports from seed indices 6 through 19 and those of the first six seeds whose bits are set in the decimal cover number. Each line in `coverNN.txt` gives a five-subset representative and a positive integer weight applied to each distinct member of its orbit. Each main cover has total weight 53,880. The checker enumerates all 76,904,685 eight-subsets and verifies that every admissible one receives weight at least 24 from the five-subsets it contains.

| Cover | Full supports kept | Admissible eight-subsets | Total weight divided by 24 |
|---:|---:|---:|---:|
| 15 | 2,080 | 11,745 | 2,245 |
| 29 | 2,080 | 11,605 | 2,245 |
| 30 | 2,080 | 10,825 | 2,245 |
| 43 | 2,080 | 12,085 | 2,245 |
| 57 | 2,080 | 13,905 | 2,245 |
| 58 | 2,080 | 13,885 | 2,245 |

Double counting with the 128-point bound gives at most $128(2080+2245)=553600$ octad points. In particular any strict improvement with the stars fixed must change at least one full support in **each** of the six retained families.

Covers 11 and 26 give a related conditional result with 2,040 full supports and total weight 54,840. They exclude candidates containing a star centre and **all four** leaves as well. If the stars and either of these smaller families are retained, any improvement must use at least one such candidate with parity opposite to that star on its leaves. The conditional checks do not exclude that possibility.

## Paired coordinates with saturated internal triples

Omit the fifth block. Pair blocks 0 and 3 label by label to form eight sites A, and pair blocks 1 and 2 to form eight sites B. A placement uses two A sites and two B sites, hence eight original coordinates. The other four copies follow by cyclic block shifts.

The 14 four-label sets in `planes` form a Steiner quadruple system. Each is listed in increasing label order. Within a plane there are six middle placements using disjoint label pairs, and twelve outer placements with one repeated label. The array `outer` specifies the latter with the low four bits for A and the high four bits for B. On the ten planes marked by `reversed` interchange local labels 0 and 1. The checker verifies that the 252 placements are distinct.

Fix one first sign at each of the 16 sites. Keep only the points matching those first signs on their four occupied sites. Record whether each pair of signs agrees or disagrees. This gives a signed word on four sites. Two words cannot contain the same signed triple of sites. They would agree on six original coordinates, with the remaining pair contributing zero if the fourth sites differ or if the last pair parity differs. Equality of both the support and all signs would give the same point.

A triple using three different labels is internal. It occurs in one middle and one outer placement. A triple using two labels is on the boundary and occurs in three outer placements in different planes. The saturation hypothesis requires every one of the 2,688 signed internal triples to occur for **each** assignment of the first signs. Every original point is counted in exactly $2^{12}$ of the $2^{16}$ assignments. Therefore a bound of 864 words per assignment gives $16\cdot864=13824$ original points. This argument allows the pair parities to depend on the first signs.

Conversely, lift a signed word by choosing the four first signs freely and enforcing its four parities. Distinct lifts of the same word differ in at least two signs. Distinct words with the same placement differ on at least two parities. For distinct placements, a three-site intersection must have at least one parity disagreement. Each disagreement contributes zero on that site. These rules prove the claimed dot-product bound. The explicit control in `baseline` has 864 words and uses every internal triple.

### Exhaustive verification

1. Each internal triple has eight sign patterns. Its two placements must have counts summing to eight. Each outer placement links two middle placements. The graph on six middle placements is connected, as checked by `setup`. Hence in plane $i$ the counts are $8-c_i$ on each middle and $c_i$ on each outer.
2. There are $672+6\sum c_i$ words. Improving 864 requires $\sum c_i\ge33$. For each of the 28 label pairs the three incident plane counts sum to at most eight, by the boundary triples. The checker finds 5,790 improving count vectors, all with entries at most three. It tests permutations against the actual placement list and reduces the vectors to 55 orbits.
3. For each middle placement enumerate all subsets of the 16 sign patterns with the required size and no Hamming-distance-one pair. On each internal triple the uncovered signs must be filled by its outer placement. Its two lists of uncovered signs have to match on the two common sites. Try every bijection with this property, rejecting any repeated signed boundary triple. The numbers of distinct boundary states for counts 0, 1, 2 and 3 are 1, 256, 2,176 and 30,720.
4. For each label pair the three chosen boundary states must be disjoint on the four triples of that pair. Repeatedly remove a state that has no extension at some pair. Branch on a plane when propagation stops. Sign flips at sites absent from previously branched planes preserve all earlier decisions, so only one state per such orbit needs to be tried. The search exhausts all 55 cases without a solution. No time limit or numerical solver is used.

For an octad-only search with the stars fixed, the six covers give a necessary condition on the supports that must move. Within the paired model, the second result also requires the search to allow unused internal triples.
