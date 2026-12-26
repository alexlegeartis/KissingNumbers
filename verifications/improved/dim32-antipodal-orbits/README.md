# An antipodal 353,024-point kissing configuration in 32 dimensions

These **176,512 antipodal pairs** match the lower bound of
[Chance Kremer / Calistra Labs](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-lower-bounds/december-17)
and [S. Ma](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing#dimensions-covered-by-cohn)
in the [26 December 2026 comparison](../../../upper_bounds/cohn_20261226.json).
The gain of **32 points** is relative to the repository’s
[previous 352,992](../dim32-35-signed-layers/nonantipodal32/). The
published lower bound stays at 353,024.

Run `python verify.py` here with Python 3.10 or later. The checker uses
the standard library, [d32.json](d32.json) and [claims.json](claims.json).
Every point has squared norm 32. Dividing by the square root of 32
gives unit vectors with pairwise products at most one half.

| Layer | Count |
|---|---:|
| Dense signs | 131,072 |
| Full octads | 1,705 × 128 |
| Partial octads | 24 × 64 + 4 × 48 |
| Roots | 496 × 4 |
| Total | **353,024** |

## Choosing the supports

Number the axes from zero and group consecutive axes in fours.
The base includes all 28 unions of two groups and 1,008 octads meeting
four groups twice each. Five seeds and a permutation group of order
1,008 generate this family. The search kept these supports and chose
the remaining full octads in orbits of a subgroup of order six. It
used the condition that each five-set can appear at most once.
The 112 selected orbits give 588 octads with block sizes 3, 1, 1, 1, 1, 1
and 81 with one axis in each group. Compared with Ma’s archive,
66 full supports leave and 66 enter. The two permutations for each
stage are given by their lists of images in `d32.json`.

For the partial octads start with the eight axes $4i+3$. For each
$i$ replace axis $4i+3$ by the other three axes of its group and omit
a pair from this ten-set. The selected omitted pairs are disjoint
within each ten-set. Four ten-sets supply four supports each and the
others supply three each. Seventeen of the 28 partial supports differ
from Ma’s list.

We first chose 64 signs per support using parities on pairs of axes
and on the coordinates common to its group. Across different groups
there are two intersections of six axes and two of five axes. Opposite
parities handle the two six-axis overlaps. On each five-axis overlap,
eight shared sign patterns initially caused conflicts. Each pattern
had four extensions on each side. We split these patterns into two
sets of four closed under negation and deleted the extensions on one
side per set. This leaves 48 signs on each of four supports. Deleting
a total of 64 signs from 28 × 64 leaves 1,728 points. The resulting
support sizes lie outside the 64-point hypothesis in the
[earlier conditional bound](../../../research/signed-support-barriers-20261225/#32d).

## Exact decoding and proof

Masks use bit zero for axis zero. The dense vectors have entries ±1,
negative on the XOR of any subset of the 17 masks in `dense`. Every
nonempty combination has weight at least eight, proving independence
and the distance bound. The all-ones mask belongs to the code, so
negation preserves it.

Each full support receives entries ±2 with an even number of minus
signs. Two different signings differ in at least two positions, and
negation preserves parity. The checker generates the two groups,
expands the orbits and checks all five-sets. Thus any other octad
shares at most four coordinates with a full one.

Each `signed` row starts with a support mask. Each subsequent pair
$[p,b]$ tests whether the number of negative signs on mask $p$ has
parity $b$. Require the first two equations. When a third and fourth
are present, exclude the signings satisfying both of those too.
The checker enumerates all possible signings, verifies closure under
negation and checks every pair of partial points. On an intersection
of size $k$ with $r$ differing signs the product is $4k-8r$.

On every unordered pair of axes take the four roots with entries ±4.
Distinct roots have product at most 16. A root against an octad has
product at most $2\cdot4\cdot2=16$. The absolute sums of octads and
roots are at most 16, which also bounds their products with the dense
signs. These checks cover all pairs.

## Credit

The dense code and starting full supports came from
[Ma’s d32.npz](https://github.com/seanmamasde/llmcosolver/blob/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses/d32.npz),
SHA-256 `b8b05b9e7bd0b02731e0290b392e62ad9eb5ab80bf77af79d43b8af7604b864f`.
The octad layer adapts [Qihong Lin’s 32D construction](https://github.com/QH-Lin/kissing-number-32/tree/f367a9c5a051c0d6821ce71324b9dfa1ead76c2e)
by the changes above. See [Lin’s notice](Lin32-LICENSE.txt),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/),
[Ma’s license](Ma-LICENSE.txt) and
[the archived source notes](https://github.com/seanmamasde/llmcosolver/blob/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses/SOURCES.md).
