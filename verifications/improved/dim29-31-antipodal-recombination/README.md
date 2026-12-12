# Antipodal recombination in dimensions 29–31

4 December 2026. Three full coordinate certificates improve the preceding verified repository bounds. These are lower bounds and not claims of optimality or worldwide priority.

| Dimension | Pinned parent | Inserted | Removed | Net gain | Verified points |
| --- | ---: | ---: | ---: | ---: | ---: |
| 29 | [232,248](../dim29-three-colour-restore/) | 616 | 592 | **24** | **232,272** |
| 30 | [248,506](../dim30-row-midpoint-packing/) | 16 | 14 | **2** | **248,508** |
| 31 | [251,524](../dim30-31-midpoint-exchanges/) | 1,926 | 1,914 | **12** | **251,536** |

The [29D and 30D frame exchanges](../dim29-30-frame-exchanges/) start from Takhanov’s later constructions and reach **232,515** and **249,336**.

The [31D mixed-head exchange](../dim31-mixed-heads/) extends this 31D certificate to **251,600**.

## Construction

For two valid codes, their common points can be kept and all remaining conflicts are between the two exclusive sets. A maximum bipartite matching gives a maximum-cardinality compatible union. Alternating closures of optional matched rows let us take different unions of that same cardinality. A move of this kind can change which points lack their antipodes, even when it adds nothing to the point count.

The searches alternate unions with signed-permuted tail copies and unions with the negative of the current code. In a union against the negative, points from already complete antipodal pairs cannot conflict with a proposed missing antipode. The entire completion therefore reduces to a small graph on unpaired rows. In 31D, a further search over candidate directions let either sign, both signs, or neither sign be selected. The paired exterior stayed fixed in that last stage. None of the discovery solvers is a premise of the final proof.

## Replay

The three complete integral coordinate files can be normalized by dividing every row by the square root of 128. Their indices are not tied to search output. `manifest.json` pins file hashes, canonical coordinate hashes, and the coordinate sets of the previous witnesses. The inverse of each saved exchange reconstructs its parent. This lets the replay verify the parent identity without downloading the 29D parent.

```sh
python -B final.py
OPENBLAS_NUM_THREADS=8 python -B verify.py --precision 64 --report /tmp/antipodal-recombination.json
```

Run from this directory and follow the repository's [CPU affinity policy](../../../AGENTS.md). NumPy suffices. The verifier checks uniqueness, squared norms 128, and every unordered pair against the exact dot-product threshold 64. Opposite-pair compression saves arithmetic without omitting interactions. It separately checks every pair involving an insertion in signed int64. The saved receipts cover **26,975,024,856**, **30,877,988,778**, and **31,635,053,880** final pairs, respectively. All observed maxima are 64. The [wider search notes](../../../research/26-31-contact-completion-20261204/) describe the tested variants and the dimensions where no gain was found.
