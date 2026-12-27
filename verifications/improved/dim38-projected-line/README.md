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

## Can another signed support be added?

With the 711,036 points fixed, **no nonzero vector with entries in {−1, 0, 1}** can be normalized and added. The following optional check proves this statement for the displayed coordinates. Vectors with unequal nonzero magnitudes and exchanges of existing points remain outside its scope.

```sh
g++ -std=c++20 -O3 -march=native -fopenmp check_extension.cpp -o check_extension
python check_extension.py | OMP_NUM_THREADS=8 ./check_extension
```

Write `n` for the number of nonzero entries. The maximum allowed product against a root or a signed octad is √(2n).

* **Weights 1–7.** A root gives product two at weight one and four at every other weight in this range.
* **Weights 8–24.** An octad can match all signs on any proper intersection. On a full intersection it can match at least seven signs, giving product at least six. For weights 8–12 and 13–17 we therefore exclude intersections above four and five respectively. For weights 18–24 we exclude intersections of size seven and keep size eight as a possibility. To enumerate the supports, the Python script checks all 171 simultaneous permutations fixing infinity on both lines. The C++ program uses one representative per orbit of the first half, then searches every second half, pruning whenever an intersection is forbidden. Only 18 or 19 positions on a single line can survive. For those supports it checks every signing against the dense banks. All 65,536 survivors violate the bound with some point on the first line.
* **Weights 25–38.** The dense banks alone exclude every candidate. Suppose `h` of the last two axes are present. A bank with `j` head disagreements and minimum body distance `d` on the selected positions gives maximum product `n − h − 2d + (h − 2j)√2`. This must be at most √(10n). The script computes the required minimum distances using integer bounds on √2.

For the last test, the four offsets are a linear function of the two head signs. Translating the body by an offset and flipping the corresponding head signs permutes the banks. We may thus fix every present head sign to positive. For each absent head coordinate we include the corresponding offset in the binary span, since both choices have the same head product.

Label each binary coset by a syndrome. The distance array starts at zero for the zero syndrome and infinity elsewhere. For each coordinate column `v`, replace each distance `D(s)` by the minimum of itself and `1 + D(s XOR v)`. After the 36 columns this gives the least weight of a word in each coset. Mark a syndrome allowed when its distances from all four offsets meet the thresholds. If positions are omitted, their signs can be chosen freely when maximizing the product with a dense row. Thus **every** syndrome obtained by toggling any subset of the omitted columns must be allowed. The search tries each possible starting syndrome and builds this entire set one omitted column at a time. It keeps only the least integer as a starting representative. A new pivot bit already set in the start would give a smaller representative by XOR with the reduced column.
