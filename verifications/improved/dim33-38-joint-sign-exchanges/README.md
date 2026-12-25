# Joint sign and support exchanges in dimensions 33, 34 and 38

Each row gives a separate constructive lower bound for the kissing number.
The comparison is with [S. Ma's published point sets](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing#dimensions-covered-by-cohn) and the [25 December 2026 table](../../../common/cohn_20261225.json).

| Dimension | Dense | Full octads | Other signed octads | Stars | Roots | Total | Comparison | Gain |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 33 | 139,264 | 232,832 | 1,536 | 336 | 1,836 | **375,804** | 375,736 | **68** |
| 34 | 147,456 | 253,568 | 832 | 592 | 1,832 | **404,280** | 404,216 | **64** |
| 38 | 327,680 | 354,560 | 512 | 448 | 2,444 | **685,644** | 685,512 | **132** |

## What changed

I used the sparse supports of the comparison witnesses as starting points.
All dense layers retain their original sizes and geometry. A full octad gives
128 points. A half family gives 64. If a pair of octads shares five or six
axes, opposite parity conditions on a common subset force a sign difference
there. This allows both supports to contribute points.

* **33D.** Exchange 19 full supports for 19 others. Replace 1,072 exceptional signings by 1,136, subject to the cancellation on axes 0 and 32. One extra star bank supplies 16 points at the cost of 12 roots.
* **34D.** Replace 50 full supports by 49. Reconfigure the ten half families into thirteen. The extra 192 signed points cover the loss of 128, leaving 64.
* **38D.** The [first exchange](https://github.com/alexlegeartis/KissingNumbers/tree/295d9206cd0ca8d458bb214c1b117545cafac173/verifications/improved/dim33-38-joint-sign-exchanges/) replaced 54 full supports by 55. Two extra star banks balanced the loss of 32 roots. It gave 685,640, also the value in [Cohn’s live table](https://cohn.mit.edu/kissing-numbers/) when rechecked on 25 December 2026.
* **38D continuation.** Swap nine of those 2,770 full supports and reselect the 28 star banks. All 512 exceptional points stay fixed. There are 112 directed centre-to-leaf incidences. The number of reciprocal pairs rises from 19 to 20, so only 92 of the 703 unordered edges are lost. The 611 surviving edges give 2,444 roots. This adds four points to 685,640.

The search first enumerated candidate eight-subsets and the full supports
blocking each. Walks through equal-size replacements exposed combinations of
supports that could move together. In 33D and 34D a discrete model selected
empty, half or full families. On each selected half support it assigned two
independent binary checks covering all eight axes. A common check with opposite
values separates two intersecting families. Infeasible combinations could
then be excluded from the support search. For the star objective, a pair
of opposite centre-to-leaf incidences costs only one set of four roots.
For the 38D continuation, the walk identified 93 full supports to release,
leaving 2,677 fixed. The integer program chose among 195 full supports and 161
star banks with 42 possible reciprocal centre pairs. It excluded incompatible
choices and counted an edge only when both directions were present. In units
of four points the score was 32 per full support plus one per reciprocal pair.
The selected configuration has 93 full supports in this pool and 20 reciprocal
pairs. Search optimality is unnecessary for the lower bound.
The certificates below can be verified without a solver or a search log.

## Reproduce the proof

Run `python verify.py` in this directory with Python 3.10+ and NumPy 2.0+.
No network access or parent files are required. The three JSON files contain
complete constructions. All axes start at zero and the low bit is axis zero.
All points have squared norm 32. Divide each by the square root of 32 to
obtain unit vectors. The required upper bound on distinct products is 16.

* Each entry in `dense` is a signed row and a list of binary generator masks. Apply every XOR combination to flip signs. In 33D only, the symbols 3 and −3 denote positive and negative 1/√2. The two split entries flip together and their direction is orthogonal to the equal tail entries of the other banks. Within the split bank collapse them to one unit coordinate. For every other comparison of dense banks the common variable entries have magnitude one. On their shared axes the verifier enumerates the span of both projected generator lists, translated by the difference of the starting signs. A minimum Hamming weight h on m common variable positions gives maximum product m − 2h, plus the product of the fixed entries. A bank's own nonzero differences have weight at least eight.
* Each mask in `full` contributes the even-parity signings with entries ±2 on its eight positions. Each pair in `partial` gives one support and its mask of negative positions. A five-subset check separates full supports from every other support, and distinct even signings differ twice or more. The verifier checks the other signed pairs explicitly using four times the overlap minus eight times the number of disagreements.
* A row of `stars` gives a centre of magnitude four and four leaves of magnitude two. Use both centre signs and all eight even leaf signings. A change of centre or at least two leaf signs suffices within a bank. On each unordered pair of axes, include all four roots with entries ±4 unless the pair consists of a star centre and one of its leaves. Distinct roots share at most one axis or disagree in sign.
* The remaining checks bound products by the sum of absolute contributions. For the split bank, rounding each split magnitude up to one is safe. For a signed octad against a 33D fixed tail, opposite signs at positions 0 and 32 cancel. The checker uses this cancellation exactly. Roots meet at most two entries of magnitude two, or a single star centre with no leaf.

## Attribution and inputs

These certificates adapt [Ma's witnesses and source notes](https://github.com/seanmamasde/llmcosolver/blob/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses/SOURCES.md).
The dense banks were reduced to affine binary generators and the sparse
families changed as described above. The original arrays are unnecessary for replay.

| Input | SHA-256 |
|---|---|
| d33.npz | `c434d81862694d6c8b1b30e430d6b9ce1f86c70a6e95c39d5a1d662072e4d6f1` |
| d34.npz | `dbcf8c9f39f06e2d9cec620b20e1fb377b1d8612fed32f27ab9192f77e88fcc7` |
| d38.npz | `bf515ef7f35ad0c65ad945e22c619244f5221a9ba287d4ea8c71557f6af05785` |

The earlier constructions include [C. Kremer / Calistra Labs](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-lower-bounds/december-17/33-38),
[Qihong Lin](https://github.com/QH-Lin/kissing-numbers-33-39/tree/0c4e2bd486061b3fd55e128ac3497bfb12b73f07),
[P. Carder](https://doi.org/10.5281/zenodo.25144720) and
[Brouwer's tables](https://aeb.win.tue.nl/codes/Andw.html).
The binary layers build on [Cheng and Sloane](https://doi.org/10.1137/0402003),
[Edel, Rains and Sloane](https://doi.org/10.37236/1360),
[Qiyuan Gu](https://doi.org/10.5281/zenodo.25225801) and
[H. Park](https://doi.org/10.5281/zenodo.25262139).
Park's material and Lin's transcription carry [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
See the [Ma](Ma-LICENSE.txt), [Lin](Lin33-LICENSE.txt) and
[Calistra](Calistra-LICENSE.txt) notices. These are lower bounds.
No optimality or publication priority is claimed.
