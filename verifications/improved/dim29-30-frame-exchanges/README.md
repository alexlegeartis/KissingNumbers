# Frame exchanges in 29 and 30 dimensions

These lower bounds start from [Takhanov’s version 0.3 certificates](https://github.com/k-nic/KissingNumbers/tree/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates). The [12 December 2026 snapshot of Cohn’s table](../../../common/cohn_20261212.json) gives the same starting counts.

| Dimension | Takhanov | Removed | Inserted | Gain | Final bound | Data |
|---:|---:|---:|---:|---:|---:|---|
| 29 | 232,392 | 1,827 | 1,950 | **123** | 232,515 | [Coordinates](data/coordinates29.npz) · [Steps](data/exchange29.npz) |
| 30 | 249,300 | 4,136 | 4,172 | **36** | 249,336 | [Coordinates](data/coordinates30.npz) · [Steps](data/exchange30.npz) |

The two middle counts compare the initial and final sets directly. Some intermediate changes cancel. Each archive contains integer rows of squared norm 128 with off-diagonal products at most 64. Divide the rows by √128 for unit vectors.

## Why entire frames can move

Split the coordinates into the octad I = {0, 2, 4, 5, 6, 10, 11, 23}, the other 16 coordinates J among the first 24, and the remaining coordinates T. All indices start at zero. Write a row as (a, b, t) in this order.

Take the Leech shell scaled to squared norm 128 and retain the rows with squared norms (64, 64) on I and J. Each distinct a has 32 partners b. Removing duplicate sets of partners gives **135 frames**. Each frame consists of both signs of 16 orthogonal vectors and the frames partition the 4,320 possible b. [frames.py](frames.py) labels the b in lexicographic order, sorts each frame’s 32 labels, then numbers the distinct sorted frames lexicographically from zero.

This allows 32 rows (0, b, t) to share a single tail of squared norm 64. For two such groups the entire compatibility test is

    max b·b′  +  t·t′  ≤  64,

where the maximum ranges over the two frames. In particular a frame can be repeated on any set of pairwise nonpositive tails. We used this test to change many tail assignments at once. The certificates also check interactions with every other layer.

## 29D

The first move trades three types of rows, described by their squared norms on I, J and T. Four frames can leave the (0, 64, 64) layer at zero net cost. On each affected complementary head, eight such rows and eight equatorial rows give way to sixteen midpoint lifts.

| Frame | Remove (64, 64, 0) | Remove (0, 64, 64) | Add (32, 64, 32) |
|---:|---:|---:|---:|
| 39 | 72 | 72 | 144 |
| 69 | 176 | 176 | 352 |
| 108 | 160 | 160 | 320 |
| 133 | 200 | 200 | 400 |

This clears conflicts with frame 120. On the tails (±4, ±4, ±4, ±4, 0), assign frame 15 to the eight patterns with an even number of positive entries and frame 120 to the other eight. Use frame 15 on both axial tails in the omitted direction. The remaining rearrangement of the (0, 64, 64) layer exchanges 376 rows for 376. Frame 72 can now contribute **208 midpoint lifts for 112 equatorial deletions**, a gain of 96.

A conflict graph around frame 72 gives 16 more points. Another search around the changed rows adds 11. In these searches each candidate is a vertex, a product above 64 is a conflict, and any candidate conflicting with a retained row outside the search is excluded. We used a Boolean optimization model for the first refinement and local independent-set exchanges for the second.

## 30D

The original (0, 64, 64) layer has 3,328 rows on four-coordinate tails and 352 on axial tails. The two tails ±8 in the last direction have only 16 rows each. Reassigning the midpoint lifts changes which frames are available there.

Move two 256-row groups of (32, 64, 32) lifts. The old groups use frames 11 and 84 with tail support {2, 5}. The replacements use frame 7 on {2, 5} and frame 11 on {0, 3}. This exchanges 256 equatorial rows for 256 others and costs eight (64, 32, 32) rows.

For the four-coordinate tails, put ±4 in each nonzero position. The following table specifies 56 tails and their frames by the omitted coordinates and parity of the number of positive entries. A blank parity class contributes no rows.

| Omitted coordinates | Even | Odd |
|---|---:|---:|
| 2, 5 | 7 | 77 |
| 0, 3 | 11 | 84 |
| 0, 1 | 47 | |
| 2, 4 | 55 | 115 |

The other 48 tails omit {0, 2}, {1, 4} or {3, 5}. Partition these into four groups of six mutually orthogonal directions with both signs, assigned to frames 15, 41, 72 and 120. The exact sign choices are in the first exchange. The four-coordinate count stays at 104 × 32 = 3,328.

The frames on the six pairs of axial tails are now 84, 47, 77, 84, 55 and 77 in coordinate order. All 12 tails carry 32 points. This adds 32 and pays the eight-row cost, leaving **24**. Local independent-set exchanges then gain 12 more.

## Replay

From the repository root, with Python and NumPy, run

```sh
dir=verifications/improved/dim29-30-frame-exchanges
OPENBLAS_NUM_THREADS=1 python "$dir/frames.py"
OPENBLAS_NUM_THREADS=1 python "$dir/verify.py"
```

The registry uses [final.py](final.py) to compare the archive sizes with the manifest. The first command rebuilds the frame partition and checks the first move. The second verifies [the manifest](manifest.json), reconstructs both parents in their original order, and checks their little-endian signed 16-bit matrix hashes. Each step records the sorted zero-based positions of the removed rows, the rows themselves, and the rows appended after keeping the others in order. To compare directly with the published archives, put `coordinates29_232392.npz` and `coordinates30_249300.npz` together and pass `--inputs /path/to/archives` to `verify.py`. The two archive hashes are pinned in the manifest.

| Dimension | Step | Removed | Inserted | After step | Final bound |
|---:|---|---:|---:|---:|---:|
| 29 | Frame exchange | 1,704 | 1,800 | 232,488 | 232,515 |
| 29 | Frame 72 refinement | 54 | 70 | 232,504 | 232,515 |
| 29 | Local exchanges | 69 | 80 | 232,515 | 232,515 |
| 30 | Frame exchange | 4,072 | 4,096 | 249,324 | 249,336 |
| 30 | Local exchanges | 64 | 76 | 249,336 | 249,336 |

The verifier checks every insertion against the entire configuration at its step in signed 64-bit integer arithmetic. Separately, the [full geometry checker](../dim27-31-joint-refills/verify_geometry.py) checks norms, uniqueness and **all 27,031,496,355 and 31,084,095,780 unordered pairs** directly from the final archives. It groups opposite pairs only where both signs occur. All products and partial sums are integers of magnitude at most 30 × 16², exactly representable in binary32. The maximum off-diagonal product in both cases is 64. See the [verification report](data/verification.json). The final bounds require no assumption about the validity of the parent configurations or optimality of the searches.
