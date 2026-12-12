# A shared construction for 25D–31D

These experiments build the coordinates from the binary Golay code. The comparison uses the strongest count previously available to this project, including the [Takhanov counts tied in the research archive](../25-27-centres-and-frames-20261212/). Only the two positive changes enter the registry.

| Dimension | Previous best | Constructed here | Difference |
|---:|---:|---:|---:|
| 25 | 197,595 | 197,202 | −393 |
| 26 | 201,236 | 201,172 | −64 |
| 27 | 210,108 | 209,758 | −350 |
| 28 | 223,528 | **224,656** | **+1,128** |
| 29 | 232,515 | 231,640 | −875 |
| 30 | 249,336 | 243,292 | −6,044 |
| 31 | 251,600 | **251,942** | **+342** |

## What changed

The [construction and exact coordinate convention](../../verifications/improved/dim28-31-quaternary-frames/) give the field arithmetic, all counts for 28D and 31D and the two full coordinate archives. The designs here specify the five other configurations in the table. The construction shares a Leech shell and the elementary midpoint operation with earlier work. Its field labels organize the assignments independently of the earlier coordinate files.

In 25D we used a separate rotation. For each of ten selected octad axes p, and for every complementary vector b in its frame, replace (±p,b,0) by (±p/√2,b,±4√2), with independent signs. This gains 640 points. Add the two poles with last coordinate ±8√2. The `extra` array stores integer coefficients with a factor √2 on the first eight columns and on the last column. The `points` rows are ordinary integers.

For 26D–30D all stored coefficients are integers. The search assigns disjoint pairs of octad axes and orthogonal pairs of tail roots. It then varies the opposite block, the two types of single-block layers and the extra pairs of endpoints used by caps. Every cap earns four points and pays two points for each endpoint line it is the first to use. The ability to share these costs changed the result in 28D.

| Dimension | Groups of eight | Single replacements | Reverse replacements | Octad plus tail | Complement plus tail | Net caps | Poles |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 26 | 4 | 2 | 0 | 64 | 128 | 64 | 4 |
| 27 | 12 | 2 | 2 | 96 | 192 | 338 | 12 |
| 29 | 30 | 24 | 0 | 416 | 832 | 0 | 40 |
| 30 | 39 | 26 | 2 | 960 | 2,432 | 0 | 60 |

Start at 196,560, add 1,024 per group, 128 per single replacement and eight per reverse replacement. The final four columns count points directly. These are individual witnesses, with no upper bound on this family.

## Replay

Run from the repository root with Python and NumPy. The first command checks all seven configurations and the second exports the 27D coordinates. All rows have squared norm 128. Normalize by √128 to obtain unit vectors.

```sh
dir=verifications/improved/dim28-31-quaternary-frames
OPENBLAS_NUM_THREADS=1 python "$dir/verify.py" 25 26 27 28 29 30 31 --workers 4
python "$dir/construct.py" 27 /tmp/coordinates27.npz --design research/25-31-quaternary-frames-20261212/data/design27.npz
```

The [five research receipts](verification.json) and [two registry receipts](../../verifications/improved/dim28-31-quaternary-frames/data/verification.json) include both the design file digests and the SHA-256 digests of the reconstructed coefficient arrays.
