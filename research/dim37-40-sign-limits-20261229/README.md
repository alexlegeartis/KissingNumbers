# Changing the signed layers in 37–40 dimensions

[check.py](check.py) tests four ways of changing whole layers. Run `python check.py` here with Python 3.10+ and NumPy. Each result depends on the stated restrictions. All four unrestricted kissing problems remain open.

| Dimension | What varies | Result |
| ---: | --- | --- |
| 37 | All pairs of tail axes and all four missing body blocks | Exactly the eight existing profiles pass the magnitude test |
| 38 | Square offsets and the two free body axes on the first line | No extra 18- or 19-sign word fits the second line |
| 39 | All six offsets, both common parity checks and all three free axes | At most 1,024 sign words on the two lines together |
| 40 | All signs and all six choices of the two extra positions on each line | At most 2,048 sign words per line |

The 39D and 40D [existing sign layers](../../verifications/improved/dim38-40-projective-sign-layers/) attain these last two bounds. A larger construction could change the projected binary code, permit other magnitudes or move signs off the specified supports.

## 37D

Keep the 2,624 full octads of the [two-octad exchange](../../verifications/improved/dim37-two-octad-extension/). Consider dense rows with unit magnitudes on 24 of the first 32 axes, omitting one of the four consecutive blocks of eight. Two of the last five magnitudes are two. For every octad require the sum of the eight selected magnitudes to be at most eight, as in the original sufficient test. There are forty profiles to try. The eight survivors coincide with the eight used by the dense banks. This test leaves open other partitions, changes of the octads and rules using the signs themselves.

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
