# Kissing configurations in dimensions 35, 36 and 37

The three integer constructions improve the lower bounds in the
[26 December 2026 Cohn table](../../../upper_bounds/cohn_20261226.json).
The comparison values come from [S. Ma’s witnesses](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing#dimensions-covered-by-cohn).

| Dimension | Dense points | Full octads | Other octad points | Star points | Roots | Total | Ma | Gain |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 35 | 180,224 | 2,138 × 128 | 0 | 752 | 1,820 | **456,460** | 456,344 | **116** |
| 36 | 229,376 | 2,388 × 128 | 576 | 0 | 2,520 | **538,136** | 537,496 | **640** |
| 37 | 262,144 | 2,615 × 128 | 0 | 560 | 2,212 | **599,636** | 594,440 | **5,196** |

Run `python verify.py` in this directory with Python 3.10 or later.
The three point sets are completely specified by `d35.json`, `d36.json` and
`d37.json`. The verifier needs only these files, `claims.json` and the standard
library. Each result is a constructive lower bound. Optimality is open.

## Rebuilding the sparse layers

Keep the dense points of Ma’s configurations. Reconstruct the sparse layers
starting from other constant-weight codes. An octad is a set of eight axes.
A full octad carries all 128 signings of even parity. We searched for a
coordinate permutation that keeps many full octads compatible with the
dense points. For a support to pass, the sum of absolute entries on it
must be at most eight for every dense row.

| Dimension | Source supports | Passed | Removed | Inserted | Final full supports |
|---:|---:|---:|---:|---:|---:|
| 35 | 2,202 | 2,086 | 209 | 261 | 2,138 |
| 36 | 2,742 | 2,367 | 10 | 31 | 2,388 |
| 37 | 2,742 | 2,397 | 47 | 265 | 2,615 |

The starting permutations are in [sources.json](sources.json). Entry *i*
gives the source coordinate assigned to axis *i*. In a repository checkout,
`python check_sources.py` regenerates the source codes, applies the permutations
and verifies the two set differences in each row. This optional calculation
is independent of the lower-bound proof.

The search indexed current octads by their five-subsets. For each alternative
eight-set passing the dense test, these indices list all the octads it
would displace. We used integer optimization and repeated exchanges, including
walks that kept the same count or temporarily reduced it. Rebuilding the
index around new solutions exposed further choices. For the last step in
35D and 37D an integer program chose octads and star banks together. Each
full octad was worth 32 times as much as a reciprocal centre-leaf pair.

* **35D.** Start from [Lin’s 2,202 supports](../dim32-35-signed-layers/source/public/a35.8.8.2202H).
  The final set has one more full octad than Ma’s and 48 reciprocal pairs
  in place of 51. The gain is 128 − 3 × 4 = 116.
* **36D.** Start from [Brouwer’s 2,742 supports](https://aeb.win.tue.nl/codes/cwc/d8/a36.8.8.2742H).
  The [orbit generator](../dim37-38-qr-merge/supports37.py) uses eight orbits
  of the diagonal action of PSL(2,11) on three projective lines of length 12,
  plus three supports. After the exchanges there were 2,391 full octads.
  On axes 8 through 15 and 32 through 35 replace three full octads by nine
  signed families of 64 points. Pair the axes in the order
  `8 9 | 10 11 | 12 13 | 14 15 | 32 34 | 33 35`. Omit one pair from each
  triple of pairs and use the [12-coordinate sign construction](../dim37-qr-flat-repack/).
  The actual signs are recorded explicitly. The replacement gains 192
  points over the intermediate construction.
* **37D.** Use the same projective code with a blank coordinate placed
  at axis 33. Of the 265 inserted octads, 230 use this new axis. Compared
  with Ma’s 2,570 full octads, 576 exceptional points and 24 reciprocal
  pairs, the gain is 45 × 128 − 576 + 3 × 4 = 5,196.

## Decoding and checking the certificates

All axes start at zero. Bit zero denotes axis zero. Every point has squared
norm 32. The maximum permitted product of distinct points is 16. Scaling by
the reciprocal square root of 32 therefore gives a kissing configuration.

* Each entry in `dense` consists of a signed row and binary generators.
  Flip signs on every XOR combination of the generators. They act only
  on entries of magnitude one. Each dimension has one rank-17 bank on 32
  axes. The remaining banks have rank 12 on 24 axes and two fixed entries
  of magnitude two. The verifier checks the rank and the minimum weight
  of every nonzero within-bank difference. For two banks, their projected
  generators span the differences on the common unit entries up to an
  offset from the initial signs. If the minimum translated weight is *h*
  on *m* such entries, the maximum product is *m* − 2*h* plus the fixed
  contribution. All fixed and variable positions are checked for consistency.
* Each mask in `full` gives entries ±2 on its eight axes, with an even number
  of minus signs. Two signings of one support differ in at least two places.
  No five-set may occur twice among full supports or in both a full and a
  partial support. Each entry in `partial` specifies one support and its
  negative mask. The verifier checks every pair of these points using
  four times the overlap minus eight times the number of shared-axis sign
  disagreements.
* In `stars` the first axis is the centre of magnitude four. Use both
  centre signs and all eight even signings of the four leaves of magnitude
  two. Within a star either the centre changes sign or at least two leaves
  do. All other products with stars and all sparse products against dense
  rows are bounded by summing absolute contributions.
* Include the four roots with entries ±4 on each pair of axes except
  centre-leaf pairs used by stars. Two different roots either share at
  most one axis or differ in sign. Against every other point a root meets
  at most two entries of magnitude two, or a star centre with no leaf.
  A star contributes 16 points and uses four directed edges. Each pair
  used in both directions saves four roots, which gives the count above.

## Inputs and attribution

The dense rows and generators encode the affine sign families in
[Ma’s archives](https://github.com/seanmamasde/llmcosolver/blob/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses/SOURCES.md).
The original files are unnecessary for verification.

| Input | SHA-256 |
|---|---|
| d35.npz | `28b8c577e20934872399df096871913b6ca55fd67d207977cf5cfb3a8c6ef1c6` |
| d36.npz | `d320520eded61664969f2f854c40dbb438cf03d8203069c824c765c5057b2f7a` |
| d37.npz | `747908690876dfe624570313ebfa53fa87eb0b3080087cab100b48be1be737c2` |

The inputs build on [Cheng and Sloane](https://doi.org/10.1137/0402003),
[Edel, Rains and Sloane](https://doi.org/10.37236/1360),
[Qiyuan Gu](https://doi.org/10.5281/zenodo.25225801),
[H. Park](https://doi.org/10.5281/zenodo.25262139),
[C. Kremer and Calistra Labs](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-lower-bounds/december-17/33-38),
[P. Carder](https://doi.org/10.5281/zenodo.25144720) and
[D. Shan](https://doi.org/10.5281/zenodo.25465709) in 37D.
The 35D supports adapt [Qihong Lin’s code](https://github.com/QH-Lin/kissing-numbers-33-39/tree/0c4e2bd486061b3fd55e128ac3497bfb12b73f07)
by the permutation and exchanges above. Lin’s data and Park’s material
carry [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
See the [Lin](Lin33-LICENSE.txt), [Ma](Ma-LICENSE.txt),
[Shan](../../../research/signed-support-barriers-20261225/Shan-LICENSE.txt) and
[Calistra](Calistra-LICENSE.txt) notices.
