# Additional constructions and searches

## Archived coordinates

The [switch families](families/README.md) include a 201,212-point 26D base, a 210,108-point 27D base and a generator for the 201,204-point antipodal 26D code. The comparison targets are the published Takhanov counts. All counts below refer to individual points, including both endpoints of any antipodal pair.

The [section replay](sections/replay.py) reconstructs the following other saved coordinate sets. Each compressed file contains the indices removed from its same-dimensional base, the new integral rows, and the complete rational part. The rational denominators are per row. The verifier checks the cardinality, squared norm 128, and pairwise inner products at most 64.

| File stem | Dimension | Points | Construction |
|---|---:|---:|---|
| antipodal27_210108 | 27 | 210,108 | Antipodal completion starting directly from the published coordinates |
| section27_210108 | 27 | 210,108 | Hybrid with 196 unpaired points, before pairing the nine components |
| section26_201212 | 26 | 201,212 | Section of the direct completion with the 348-point kernel |
| section34_201192 | 26 | 201,192 | 34 fibre classes with a 392-point interior |
| section33a_201192 | 26 | 201,192 | Remove class 21 and refill the complement |
| section33b_201192 | 26 | 201,192 | Remove class 132 and refill the complement |
| section32_201192 | 26 | 201,192 | Remove both classes and refill the complement |

All four 201,192-point sections have 200,800 exterior points. Class removal costs 128 points per class, recovered in the Barnes–Wall layer. In the 34-class section the 392-point interior adds 20 points over the 372-point starting interior. The table counts coordinate sets and makes no pairwise noncongruence claim.

Run these commands from this directory using Python 3 and NumPy.

```sh
OPENBLAS_NUM_THREADS=2 python sections/replay.py
OPENBLAS_NUM_THREADS=1 python fibre_model/replay.py
```

Pass `--output DIRECTORY` to the section replay to keep full coordinates. Without that option the replay uses temporary files.

## Finite fibre assignment model

The 32-class table fixes the class IDs left after removing classes 21 and 132. Each remaining class has 56 choices of a pair of fibre heads. The three columns of `row` in [the archived instance](fibre_model/csp_model.npz) are the class ID and its two head IDs. The Boolean array `ca` marks forbidden pairs of choices, and `c` lists the required classes. The replay branches over every compatible assignment and obtains exactly 128. This count applies to this table with its fixed class set and head palette.

## Search outcomes with limited scope

- The transformed-parent search tested 1,002,734 candidate–parent combinations in 26D and 2,720,562 in 27D without a strict gain. Searching the nine regions jointly using 1,500 continuous-direction trials per dimension produced 379 additional candidate directions in 26D and 253 in 27D. Repacking the tested directions retained the original size.
- In the 27D projective search, 14,226 candidate lines were individually compatible with some assignment of the nine paired switch regions. Each conflicted with at least four of the fixed lines. The tested exchanges produced no 105,055-line configuration.
- In 26D the discrete kernel search mixed signed integer lines and rational 26-point blocks across frames. The best recovered kernel had 348 points. A separate numerical experiment released an entire 26-point block into the ambient space and attempted to fit 27 points. Its best trial still violated the kissing inequality.
- An independent search using translated Leech layers yielded 198,797 points in 26D and 200,707 in 27D. These are historical run counts. Its temporary coordinate files were unavailable during repository preparation. The replay commands above cover the archived families, sections and finite model.

The heuristic searches describe the tested pools and provide no upper bound for the unrestricted kissing numbers.
