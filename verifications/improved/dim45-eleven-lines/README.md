# Eleven orthogonal lines in dimension 45

The 45-dimensional kissing number is at least **7,672,868**. The construction keeps every position of the [nine-group section](../dim45-nine-movable-groups/) and adds both signs of eleven mutually orthogonal directions.

| Part | Points |
|---|---:|
| Fixed directions in the section | 6,703,843 |
| Positions refitted in groups 5–7 and 10–15 | 969,003 |
| Two poles | 2 |
| Ten equatorial lines, both signs | 20 |
| **Total** | **7,672,868** |

[Yingying Yu’s LoopOPT construction](https://github.com/YUYING07/LoopOPT/releases/tag/kissing-45d-7672849) added three points to the same 7,672,846-point section. Its equatorial addition suggested looking at the whole set of lines through that shell. The new fit starts from the original anchors and uses no fitted coordinates from LoopOPT. The gain is **22** over the section and **19** over LoopOPT.

## Replay

Run from this directory with Python, NumPy and a C++17 compiler supporting OpenMP and 128-bit integers. Allow 50 GB of free scratch space. The large central comparison can take substantial time on a CPU.

```sh
OPENBLAS_NUM_THREADS=1 python verify.py --workers 8 --save rays.npy
OPENBLAS_NUM_THREADS=1 python verify.py --workers 8 --rays rays.npy
```

The first command constructs and verifies the configuration. The second skips the fit and verifies the saved integer array. Both commands check all classes of pairs. Keep Python assertions enabled.

* `--cache DIRECTORY` saves or reuses the body enumeration. The verifier checks the norms, residues, populations and distinctness. A saved array requires the same enumeration order.
* `--work DIRECTORY` sets the parent of the temporary directory. It defaults to the current directory.
* `--cuda` uses the [integer CUDA kernel](../dim45-nine-movable-groups/core.cu) for the central comparison.
* `--audit-anchors` additionally checks the product bound and congruence for **every** pair of the original anchors. Either GPU option requires nvcc and a GPU supporting sm_86.

The array has shape `(987957, 45)` and signed 64-bit entries. It follows `ORDER[:12]` of the [previous verifier](../dim45-nine-movable-groups/verify.py), including the 18,954 fixed positions of groups 20–22. The remaining fixed points come from the section. The 22 new rows are reconstructed exactly by `directions` in [verify.py](verify.py). Each ray is normalized separately using the metric below.

## Finding the directions

Write a point as a body in the rank-44 section and a height. The metric is $H=\operatorname{diag}(G,8748)$, where $G$ is the [section Gram matrix](../dim45-p48m-partial-section/section.npz) restricted to the section basis. The ten rows of [lines.txt](lines.txt) multiplied by 162 are bodies of residue class 63 modulo 324 in the section numbering. Give them height zero. The remaining line has zero body and height 6. The verifier checks that the Gram matrix of the eleven representatives is $36\cdot8748 I_{11}$.

In each of groups 5, 6 and 7, exactly 3,156 anchors have product $24\cdot8748$ with one of the new points. Their cosine is $24/\sqrt{60\cdot36}>1/2$. Refitting all nine groups together lets these 9,468 positions move away from the new points while maintaining separation from their previous neighbours. All eleven lines stay fixed throughout the fit.

The [numerical solver](../dim45-nine-movable-groups/proposal.cpp) starts at zero displacement. Two further passes rebuild the list of close pairs before refining the fit. Rounding in the section basis at scale $10^8$ gives integer rays. The proof uses only those rays and exact tests of the original geometry. A numerical tolerance never certifies a pair.

## Pair coverage

For the original **29,436,279,033,435** pairs, follow the [nine-group argument](../dim45-nine-movable-groups/#why-the-checks-suffice). In units of 8,748 each pair of groups has an integral upper bound $p$ on the original product for distinct positions. Products below the peak are at most $p-12$. The default calculation uses the P48m minimum, its norm congruences and the calibrated shell identities of the [D₄ section](../dim44-d4-section/).

The optional [exhaustive check](anchors.cu) verifies these two product assertions directly on the recovered anchors. Set $f=xH/324$ and write a second anchor as $o+324b$ using the first row $o$ of its family. The verifier checks integrality and ranges, including $324\mid(27p-fo^T)$. The GPU checks $fb^T\le(27p-fo^T)/324$ for every earlier row against each column. The signed byte products accumulate in signed 32-bit integers. This proves the peak bound and the step of 12 for these explicit arrays without using any lattice minimum or shell population to bound a pair.

The angular limits in radians are 0.02302 for the 9,468 selected positions, 0.01497 for the rest of groups 5–7, 0.05605 for groups 10–12 and 0.02173 for groups 13–15. The verifier proves them using integer squared products with the anchors. For a positive limit $d/10^5$ it checks a chord of at most $(d-1)/10^5$. This suffices since $2\sin(t/2)\ge t-t^3/24$ and $t\le0.05605$.

For combined displacement at most $t$, an initial cosine at most $1/2-0.8661t-t^2/4$ suffices by the triangle inequality for angles. The verifier checks this inequality group by group, including the next possible product below each peak. The increased angular limits require two additional sets of peak tests.

* Compare the 9,468 positions with group 0 at product 32.
* Between distinct groups among 5–7, compare selected positions on both sides at product 28. The angular test suffices whenever either endpoint is outside the selection.

The [integer checker](../dim45-nine-movable-groups/integer.cpp) compares twice the actual product to a lower bound on the product of the norms, using integer square roots rounded down. The recorded fit passed 4,981,645,781 explicit tests in that checker, including the 22 by 987,957 block. The number can vary with the fit. For the other fixed rows, one absolute product tests both signs of a line.

In total, the 22 new rows give **168,802,612** comparisons with old positions and **231** among themselves. With the original pairs this covers **29,436,447,836,278** unordered pairs. Positive norms and angular separation of at least 60° exclude repeated directions.
