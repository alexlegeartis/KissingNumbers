# Large coordinated rebuilds in 26D and 27D

**No new kissing-number lower bound.** The targets remain strictly above Takhanov's [201,212 in 26D](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2) and [210,108 in 27D](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). This campaign changes whole exterior banks, not just individual points in the incumbent central section.

## An exact 8,296-for-8,296 replacement in 26D

Replace **8,192 midpoint points and all 104 original chamber points** simultaneously. The resulting 201,212-point code is not congruent to Takhanov's. The 104 new chamber points are strictly separated from all other points, with unit dots at most **0.49801**. Consequently each can move independently by a chord of length `9/10000` in the full unit sphere in R²⁶ without breaking the code. This is a new arrangement at equal size, not a larger packing.

The 4,416 midpoint bodies form 18 components under the body-dot threshold `>32`. Reflect the last tail coordinate of both signs over the 4,096 bodies in the largest component. The component sizes are 4,096, 256, and sixteen fours. In the ten-coordinate frame use the [104-ray construction from the preceding campaign](../26-27-section-rebuild-20261204/slack26.json), reflected on the same ambient coordinate. These are exact directions, not rounded floating-point coordinates with claimed tolerance. In particular at least one normalized dot with a retained frame axis is irrational, which separates the new configuration from the completely rational normalized Gram matrix of the reference.

[The coordinates](construction26_201212.npz) are in two banks. Divide each `integer_rows` entry by `sqrt(128)` for unit normalization. Embed each row `a` of `normalized_rays` by assigning `a @ orthogonal_frame / (sqrt(128) * ||a||)` to the listed `kernel_coordinates`. All other coordinates of those 104 points are zero. [The verifier](verify_giant26.py) reproduces the literal coordinate banks and checks all changed pairs using bounded integer products and signed squared comparisons. The full replay independently checks all **20,222,113,278** integer–integer pairs; the chamber audit covers the pairs involving the other 104 points.

## Searches allowing substantial changes

| Search | 26D | 27D |
| --- | ---: | ---: |
| Integer donor directions per Golay-octad chart | 31,668 | 87,708 |
| All 759 octads, holding each local exterior fixed | 35 octads with donors, 4,992 labelled donors | 187 octads with donors, 33,440 labelled donors |
| Distinct donors from the 759-octad census | 4,992 | 30,848 |
| Paid exchanges across different octads, allowing up to 3 outer deletions for donors on 160 sampled octads and 8 total per exchange window | 5,144 donors, 58,299 tested windows, no gain | 12,816 donors, 71,424 tested windows, no gain |
| Novel signed residual directions after letting the central code and the head bank change | 135,808 | 36,896 |

The local integer bank is the union of the 240 E8 roots, every E8 contact midpoint with any native signed tail, norm-64 axial heads with the stated sparse body alphabet, and the pure poles. Each host section is the eight octad coordinates together with all added coordinates. The exterior checks are over all actual projected rows with their multiplicities. Payable donors can come from different octads in the same exchange. A tested exchange window is an individual donor's complete blocker set or the union of two intersecting donor blocker sets with at most eight deletions. The oracle considers all donors whose blocker sets are contained in the window and exhausts compatible subsets large enough to give a gain. This is not an exclusion of all larger windows or of all finite subsets of the unpriced bank.

I also released complete native projection classes and then split the 32-projection classes into independent half-banks. The menu includes arbitrary signed rows and rational normalized residual amplitudes of denominator 3 or sparse denominator 5, rather than only the original square templates. The whole-kernel exchanges were allowed to replace central, native, and auxiliary rows in the same cardinality optimization. The larger problems were time-limited, and `UNKNOWN` entries in [results.json](results.json) are not exclusions.

The phase-coupled tests also allowed coherent switches of the old midpoint groups. The 27D solver returned `INFEASIBLE` for a strict improvement from the 4,520-donor subpool with total original toll at most four, even with arbitrary simultaneous group switches and individual old-point deletions in the model. The wider 27D and 26D subpools timed out without an improved witness. Separately, numerical searches moved whole orthogonal native frames and the central block together. Their best iterates still violate the kissing constraint, so none is a certificate.

## Reproduction

Use NumPy and SciPy for the exact replays, and OR-Tools for the native and joint section searches. Download the pinned [`d26_certificate.npz`](https://raw.githubusercontent.com/k-nic/KissingNumbers/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d26_certificate.npz) and [`d26_blocks.json`](https://raw.githubusercontent.com/k-nic/KissingNumbers/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d26_blocks.json). Both are authenticated. The 27D coordinate file is already archived in the repository. The native model builder is [native.py](../26-27-coupled-rebuild-20261204/native.py).

From this directory, set `CERT` and `BLOCKS` to the downloads, `D` to 26 or 27, and `RUN` to a new scratch directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B verify_giant26.py "$CERT" "$BLOCKS" --full
python -B octad_census.py "$D" "$CERT" "$RUN/strict" --workers 8
python -B octad_census.py "$D" "$CERT" "$RUN/paid" --outside-budget 3 --limit 160 --selection hotspot-mix --workers 8
python -B octad_windows.py "$D" "$CERT" "$RUN/strict" "$RUN/paid" --cap 8 --workers 8 --output "$RUN/windows.json"
```

On the project host pin compute jobs to `taskset -c 0-126` and budget nested workers as described in [AGENTS.md](../../AGENTS.md). Do not run these verifiers with Python optimizations that disable assertions.
