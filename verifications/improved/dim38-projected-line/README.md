# A 17-coordinate projection gives 711,036 kissing points in 38D

The [five-coset construction](../dim38-five-sign-cosets/) gives 710,652 points. Changing the dense offsets, the placement of the projective octads and the binary code on the first line gains **384**. The line grows from 640 points to 1,024.

| Family | Squared norm | Points |
| --- | ---: | ---: |
| Four dense banks of 65,536 | 40 | 262,144 |
| Even signings of 3,477 octads | 8 | 445,056 |
| Four roots per pair of axes | 8 | 2,812 |
| Translated binary code on one projective line | 19 | 1,024 |
| **Total** | | **711,036** |

## Construction

Normalize each row separately. Axis labels and bits are numbered from zero. The [two-line construction](../dim38-40-two-projective-lines/) supplies the octads, roots and the 16 binary generators on 36 axes. Its [dense data](../dim38-40-two-projective-lines/dense.json) give the generators. The square offsets change here.

Translate the binary span by the offsets below. A set bit means a negative sign. Append the indicated pair multiplied by √2 to each of the 36-sign rows.

| Offset | Last two signs |
| ---: | :---: |
| 0 | + + |
| 144999922 | − − |
| 10526116 | + − |
| 134486102 | − + |

The minimum binary distances are ten inside each bank, eight between adjacent vertices of the square and six between opposite vertices. These give products at most 20. The eight largest magnitudes sum to `6 + 2√2`, whose square is at most 80. This bounds products with signed octads. A root contributes at most `4√2`.

Assign the first projective line to the axes

    0 1 5 6 8 9 11 14 15 21 22 23 25 26 27 32 35 2 3

and the second to the remaining axes in increasing order. The new vectors have signed units on all 19 axes of the first line and zero elsewhere. Every octad meets that line on at most six axes, so the product is at most six. For a root the product is at most four. Both values meet the cutoff since `4 × 6² ≤ 19 × 8`.

### Three forced sign differences

Take the XOR of the following four-bit columns at the negative positions of a projected word, in the same order as the first line.

    1 2 4 8 1 14 8 11 7 4 2 14 11 7 2 7 11 0 0

Each dense generator and each new offset gives zero. The final two zero columns leave those signs free. On the first 17 positions the projection has rank 13, with four independent parity equations. The value 13 is absent from both the columns and their pairwise XORs. Any word giving 13 must therefore differ from every dense projection in at least three positions.

For the line itself, take the binary span of the following ten masks and XOR every word with 35.

    448512 270343 53262 18461 106533 14410 2219 6517 1930 627

The span has dimension ten and minimum weight five. Each translated word gives 13 under the column test. Within the new layer the maximum product is `19 − 2 × 5 = 9`. Against a dense row it is at most `19 − 2 × 3 = 13`, and `4 × 13² ≤ 19 × 40`. The margins apply after normalization as well.

The search first selected 17 coordinates with a projected class at distance three. It then restricted the square offsets to preserve the same projection equations. To find the sign code, we appended an overall parity bit, searched for linear subspaces of minimum weight six and joined compatible translates. Deleting the parity bit gives the masks above. No optimality claim is made.

## Replay

From this directory use Python 3.10+ and the standard library. The main proof reconstructs all four layers and checks their interfaces using integer arithmetic.

```sh
python verify.py
```

An independent C++20 check reads the coordinates and verifies all **252,785,741,130** unordered pairs. OpenMP is optional.

```sh
python export.py points38.bin
g++ -std=c++20 -O3 -march=native -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs points38.bin
```

The file holds 711,036 rows of 38 signed bytes in the table order, with no header. Multiply the last two entries of each of the first 262,144 rows by √2, then normalize each row. The file's SHA-256 digest is `c151f8f9980dca97e08c60609b6a268ee2962b371f1c8487e2cbb93f2afef1e8`.
