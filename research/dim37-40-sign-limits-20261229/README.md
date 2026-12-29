# Changing the signed layers in 37–40 dimensions

[check.py](check.py) tests four ways of changing whole layers. Run `python check.py` here with Python 3.10+ and NumPy. Each result depends on the stated restrictions. All four unrestricted kissing problems remain open.

| Dimension | What varies | Result |
| ---: | --- | --- |
| 37 | Any 24 signed body axes and five real coordinates | 131,072 points at most by magnitudes, 132,032 using signs with the main code fixed |
| 38 | Square offsets and the two free body axes on the first line | No extra 18- or 19-sign word fits the second line |
| 39 | All six offsets, both common parity checks and all three free axes | At most 1,024 sign words on the two lines together |
| 40 | All signs and all six choices of the two extra positions on each line | At most 2,048 sign words per line |

The 39D and 40D [existing sign layers](../../verifications/improved/dim38-40-projective-sign-layers/) attain these last two bounds. A larger construction could change the projected binary code, permit other magnitudes or move signs off the specified supports.

## 37D

Consider replacing all 32 banks of 4,096 points in the [601,356-point construction](../../verifications/improved/dim37-two-octad-extension/). Each replacement point has 24 entries of magnitude one on **any** of the first 32 axes, eight zeros on the other body axes and **any real tail** of squared norm eight on the last five axes. Supports, signs and tails can vary from point to point. The main code consists of the other 131,072 dense points with 32 unit entries and zero tails.

* The absolute magnitude test against the 2,624 full octads gives an exact maximum of **131,072** replacement points. This holds even after discarding any eleven full octads.
* Using actual even sign parity and retaining the main code and all full octads gives an upper bound of **132,032**, leaving room for at most 960 extra points in this layer. Keeping all current banks precludes any single insertion of the specified form.

Run the additional check from this directory. [project37.cpp](project37.cpp) enumerates the 10,518,300 supports. [tails37.py](tails37.py) supplies the input from the original construction, verifies the thresholds and solves the sign equations.

```sh
c++ -O3 -std=c++17 project37.cpp -o project37
python tails37.py ./project37
python ../../verifications/improved/dim37-two-octad-extension/verify.py
```

### How many full octads obstruct a change?

Let $B$ be the eight omitted axes and $x_i$ the five absolute tail entries. For each octad write $J$ for its tail positions and $c$ for eight minus its number of active body positions. Thus $c\ge |J|$. The magnitude test requires $\sum_{i\in J}x_i\le c$. An old profile is one of the eight existing choices of $B$ and a pair of tail entries equal to two, with the other entries zero.

| Change to one point | Minimum full octads failing the magnitude test | Example omitted mask | Tail magnitudes |
| --- | ---: | --- | --- |
| New profile | 12 | `0xbf04` | 2, 0, 2, 0, 0 |
| New profile compatible with the main code | 15 | `0xff0000` | 2, 2, 0, 0, 0 |
| New omitted set compatible with the main code | 28 | `0x2e0035` | 2, 1, 1, 1, 1 |

The examples attain the indicated costs for the stated tests. They do not establish an increase in the number of points.

Here are the finite tests that cover all real tails. Call $x_i>1$ large. At least one entry is large.

1. An entry above two violates every octad containing it with $c\le2$. If all entries are at most two and just one is large, the norm forces a permutation of $(2,1,1,1,1)$.
2. With three or more large entries choose any three. Every octad with $c$ equal to the positive number of selected entries in it fails.
3. For exactly two large entries $m\ge n>1$ we have $m+n>3$. Otherwise $m^2+n^2\le(3-n)^2+n^2<5$ and the other three squares sum to at most three. Every octad meeting the pair once with $c=1$ or twice with $c\le3$ fails.
4. If the pair and $B$ belong to an old profile, consider each of the other three entries $y$. If each satisfies $y+n\le2$, the squared norm is at most $4+n^2+3(2-n)^2=8+4(n-1)(n-2)$. Equality at eight forces the old profile. Otherwise for some $y$ both pair sums with $y$ exceed two. All octads containing $y$ and one of the pair with $c=2$ fail.

The C++ loop checks case 1 for the threshold 12 and counts the $c=1$ singleton violations for each axis. Only 400 omitted sets can have two large entries for fewer than 12 deletions. The Python check applies cases 2–4 to them. It runs all cases again with the larger thresholds on the 88 supports compatible with the main code.

For each of the eight old profiles there are four signed tails. With the same body support and signed tail, two words need Hamming distance at least eight. Puncturing one position leaves minimum distance at least seven. The disjoint radius-three balls have size $1+23+253+1771=2048$, giving at most $2^{23}/2048=4096$ words per signed tail. The existing banks attain $8\cdot4\cdot4096$.

### Using the sign parity of the octads

A body must have Hamming distance at least four from every projection of the main code onto its 24 positions, since a match at distance $d$ gives product $24-2d$. Starting with the 15-bit syndrome of the main code, quotient by the columns indexed by $B$. A syndrome at distance at least four is missing from the sums of up to three remaining columns. The exhaustive loop finds the following possibilities. The Python check independently recomputes the quotient distances for each surviving support.

| Syndrome bits after projection | Syndromes at distance at least four | Supports |
| ---: | ---: | ---: |
| 7 | 1 | 48 |
| 8 | 2 | 24 |
| 8 | 6 | 12 |
| 8 | 13 | 4 |

For each such support and each tail axis there is a singleton octad with $c=2$. Its omitted body coordinate permits either parity, so $x_i\le2$. For any violation forced by cases 1–4, a zero on the octad would allow its signs to match the point and correct parity at the zero, producing a conflict. In particular $c>|J|$ rules out the case. Otherwise the negative sign mask must have **odd** intersection with that octad. Solve these necessary linear equations over the binary field together with each allowed main syndrome. Free signs, including any on zero tail coordinates, are allowed in this upper bound.

For profiles outside the original eight, only the following body sign masks survive these necessary tests, counting distinct masks on each support.

| Omitted mask | Number of body sign masks |
| --- | ---: |
| `0xff` | 96 |
| `0xff00` | 92 |
| `0xff0000` | 74 |
| `0xff000000` | 216 |
| `0x2e2e00` | 2 |

A fixed signed body contributes 24 to its product with itself. Two points with that body must have opposite tails, so there are at most two points per exceptional body. This gives $131072+2\cdot480=132032$.

Finally retain all current banks. For any of the original four supports each of its eight banks has binary covering radius four. The candidate tail must therefore have nonpositive product with every bank tail. They form four perpendicular antipodal pairs, forcing the candidate onto the fifth axis, contrary to $x_i\le2$. For `0x2e2e00` the only surviving magnitudes are $(1,1,1,2,1)$ with full negative masks `0x17d8d191d2` and `0x82700402d`. Both pass all full octads and the main code. Each conflicts with eight existing banks by direct projected distance checks.

## Binary projection test

The 38D and 39D experiments use the same [36-bit generator matrix](../../verifications/improved/dim38-40-two-projective-lines/dense.json). On a chosen support, row reduction gives a quotient map. Starting from the zero coset, process each coordinate once, keeping the minimum weight obtainable in each coset with the processed positions. This gives all distances to the projected code. Deleting positions can only decrease a covering radius. In body units a dense row has squared norm 40. Against a word with $n$ signed units its product must be at most $\sqrt{10n}$.

## 38D

Retain the first seventeen body axes of the [projected line](../../verifications/improved/dim38-projected-line/) and any two additional body axes. The other projective line uses seventeen body axes and the two square coordinates. Even before removing the two free axes, the projection onto the nineteen remaining body axes has covering radius two. Every translated bank has the same radius.

For any proposed word of weight 18 or 19 on the other line choose the square vertex matching its $k$ head signs. A dense row of that bank has product at least $n-k-4+k\sqrt{2}$. This is at least 14 and exceeds the cutoff. The square is in the given coordinate orientation.

## 39D

Keep the three head axes on the first line and allow signed units of weights 18 through 20 on either line. Use the same orthogonal head frame as in the sign-layer construction. The first line contains two disjoint seven-sets of common parity and any three other body axes. Common parity means the parity is constant across all dense banks.

Translate all body signs to set one of the six offsets to zero. This preserves the sign distances and the property of common parity. The six banks have head vectors of length two at the vertices of a regular octahedron. Adjacent offsets need binary distance at least eight, opposite ones at least six. The full quotient has maximum distance eight. Of its $2^{20}$ elements, 1,781 have distance eight from zero. Choose the least of the four neighbors of zero, enumerate its two adjacent neighbors in increasing order and then the two opposite partners. The replay finds 21 unordered lists of paired offsets. The 77 weight-seven dual checks give exactly one disjoint pair common to any given list, and this pair is the same for all lists.

* On the second line, the union of the six projections already has covering radius two on all 22 body axes outside the checks. The product is at least $n-4$.
* For every choice of three free axes the first line's seventeen body axes have covering radius two in each bank. With $k$ of the three head axes occupied, some head has product at least $2\sqrt{k/3}$ by orthogonality. Therefore $n-k-4+2\sqrt{k/3}$ is a lower bound for the largest dense product. For $18\le n\le20$ and $n-k\le17$, only $n=18$, $k=3$ survives.
* For that case the fifteen body axes must contain both seven-sets. Every other fifteen-subset has projected radius at most one. On the surviving subsets the two parity checks span all constraints. Each word must have odd parity on both sets after the translation. A matching dense body product of eleven is attained in every bank. The exact head test leaves precisely the four cube signs with first and second signs equal.

Split the words by their first head sign. Within a part the three head axes contribute at least one, and the extra body axis contributes at least minus one. The fourteen common signs must therefore have distance at least three, hence at least four by parity. Fixing the seven signs in the second set leaves at most eight choices on the first set. Indeed, for $M$ binary words of length seven and distance four, summing distances gives $4\binom{M}{2}\le7M^2/4$, so $M\le8$. This also rules out duplicate fourteen-bit words. The total is at most $2\cdot64\cdot8=1024$.

## 40D

Keep the [two ordered lines and five dense banks](../../verifications/improved/dim38-40-projective-sign-layers/verify.py). Use signed units on the first sixteen positions and any two of the remaining four. At squared norms 18 and 32 the cutoff is twelve. For each of six supports, project all five banks and test every signing. On each line the union contains 8,192 distinct sixteen-bit prefixes.

Group them by the last twelve bits, the parity of the first four bits and whether positions one through three contain at least two negatives, numbering from zero. This gives 2,048 groups. Two prefixes in a group differ in at most two of those three positions. Equal parity then bounds their full distance by two. Even if the remaining signed units contribute minus two, the product is at least $16-4-2=10$, above the cutoff of nine. Thus one can keep at most one word per group. Changing which sixteen positions are shared or varying the weight falls outside this test.
