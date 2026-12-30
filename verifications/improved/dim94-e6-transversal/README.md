# All 72 E6 heads in dimension 94

An order-three isometry partitions the 72 roots of a scaled $E_6$ into 24
orbits. A transversal can be labelled by two symbols modulo eight. Its three
images use three different alphabets on the remaining coordinates. This
replaces 68 fibres by 72, adding **4,294,967,296** points.

| Layers included | Lower bound in 94D |
|---|---:|
| Dense alone | 77,309,411,328 |
| Dense and the original shifted dodecacode | 78,425,096,192 |
| Dense and all retained sparse layers, including the shifted layer | **78,452,051,192** |

Run [verify.py](verify.py) in this directory with Python 3.10+, NumPy and
threadpoolctl. The optional [d5.py](d5.py) replay for 93D also needs a C++17
compiler. Both use inputs from sibling packages.

```sh
python3 -B verify.py
python3 -B d5.py
```

## The dense configuration

Use the length-24 free rank-12 code over $\mathbb Z/8\mathbb Z$ of
[Duursma, Greferath, Litsyn and Schmidt](https://doi.org/10.1109/18.923742)
with the [stored generator](../dim92-96-shifted-dodecacode-outer-extension/z8_generator.json).
Assign weight zero to zero, four to four and two elsewhere.
The [source replay](../dim88-96-z8-golay/source/replay.py) checks minimum
homogeneous weight 24. It enumerates the $4^{12}$ words modulo four for
the even case. Binary residues of weight at least 12 already contribute
24. For each of the 759 remaining octads, restrict a lift to the 16
outside positions and divide by two. Elimination excludes all 5,489
vectors of Lee weight below four in the resulting coset, so the outside
positions contribute at least eight. The initial triangular block has
unit diagonal. Fixing two symbols leaves exactly $8^{10}$ words.

For $u=4u_2+2u_1+u_0$ take three frames in four dimensions. The first is
the signed Walsh frame with entries $(-1)^{u_2+u_0x+u_1y}$ for binary
$x,y$. The second reverses its first coordinate. The third is
$2(-1)^{u_2}e_{u\bmod4}$. In one frame products are $4p(u,v)$ where
$p(u,v)=[u=v]-[u=v+4\bmod8]$. Between frames absolute products are two.
The unshortened same-frame product for distinct words is at most
$96-2\cdot24=48$.

[e6.py](e6.py) gives the eight rows $A$, four rows $B$ and twice the
isometry $T$ in the metric $\operatorname{diag}(3,1,1,1,1,1)$. For the
three possible first symbols 0, 1, 2 use respectively $A_j$,
$-A_{j\mathbin{\mathrm{xor}}4}$ and the rows of $(B,-B)$ indexed by the
second symbol $j$. For colour $s=0,1,2$ apply $T^s$ and encode the
remaining 22 symbols in frame $s$. Lift $(a,b,c,d,e,f)$ to
$(a,-a,b,c,-a,d,e,f)$ to compare with [heads94.json](heads94.json).

The replay checks $T^2+T+I=0$, the metric, and equality of the lifted set
with the 72 scaled roots in that subspace. Each vector has squared norm
$8+88=96$. Within a colour the head product is at most the deleted
$4(p(i,k)+p(j,l))$ for prefixes $(i,j),(k,l)$. Between colours the product
is at most $4+22\cdot2=48$. The integer tests cover 828 within-colour
and 1,728 cross-colour pairs.

## Sparse transfer

The [shifted outer layer](../dim92-96-shifted-dodecacode-outer-extension/)
uses twelve ordinary rows of squared norm eight and a zero head. An
occupied row has two entries of magnitude two and product at most four
against a dense row. The original replay includes all 143 exceptional
outer pairs at distance eight. This gives another $1064\cdot4096\cdot256$
points independently of later additions.

For the full bound retain the [latest sparse layers](../dim94-96-dodecacode-parity/).
Their 1,142,639,864 points already include the shifted contribution.
All ordinary alphabets are unchanged. In the six physical head coordinates
$(b,c,d,e,f,\sqrt3\,a)$ every absolute entry is at most two and
$|b|+|c|+|d|+|e|\le4$. Hence an axial or flat head row costs at most four,
as in the [earlier head proof](../dim89-96-heads-and-rows/). Six-row or
six-site points of squared norm 24 cost at most 24, six entries of magnitude
four cost at most 48 and a root of squared norm two costs at most four.
The unchanged sparse–sparse comparisons are inherited. The replay verifies
the changed interfaces and the ledger in [claims.json](claims.json).

$$74157083896-68\cdot8^{10}+72\cdot8^{10}=78452051192.$$

## A restricted obstruction in 93D and 94D

Keep this assignment or the [46-fibre assignment in 93D](../dim93-z8-split-d5-heads/).
Under the same sufficient product inequalities, no single additional full
fibre fits in an unused slot, even after fixing $s$ further symbols in every
fibre for $0\le s\le9$. Allow an arbitrary real head $(x,y)$ with $s$
additional four-dimensional blocks in $y$. Write $b=88-4s$ and
$N=b+\|x\|^2+\|y\|^2$. The within-fibre test
$48-4(2+s)+N-b\le N/2$ implies $N\le96$.

For every free initial pair in a colour, two old opposite heads of squared
norm eight have deleted products $P,Q$ with $P+Q\le0$.
[saturation.py](saturation.py) checks all 120 and 146 free pairs. If $v$
encodes the additional symbols, all continuations $w$ occur above both old
heads. Adding the two same-colour inequalities and maximizing over $w$ gives

$$96-P-Q+2\max_w\langle y-v,w\rangle\le\sqrt{96N}\le96.$$

The frames span and are centrally symmetric. Thus $N=96$, $y=v$ and
$\|x\|^2=8$. Every old large head $u$ then has $|\langle x,u\rangle|\le4$.
Indeed distinct same-colour initial pairs delete at most four, and across
colours one can choose each extra symbol to give product two. All large
heads occur in opposite pairs.

In 93D the two largest absolute entries $a\ge b'$ satisfy $a+b'\le2$
by the $D_5$ roots. Hence $\|x\|^2\le(2-b')^2+4(b')^2\le5$. In 94D
expanding the second and fourth moment tensors over the 72 roots gives
$\sum_u\langle x,u\rangle^2=96\|x\|^2$ and
$\sum_u\langle x,u\rangle^4=288\|x\|^4$. At squared norm eight the ratio
is 24, whereas the two-sided bound allows at most 16.

## Reassigning the specified 93D palette

Allow the 40 roots $2(\pm e_i\pm e_j)$, ten vectors $\pm e_i$ and 32
sign vectors divided by two. Call the latter two types small. For a pair
of heads write $p$ for the sum of the two symbol scores within a colour,
or one between colours. Use the test

$$48-4p+\langle x,y\rangle\le\tfrac12\sqrt{(88+\|x\|^2)(88+\|y\|^2)}.$$

Repetition is impossible. Distinct small heads in one colour require $p=1$,
so their slots lie in one row or column with no opposite varying symbols.
By symmetry use $(0,0),\ldots,(0,k-1)$ for $k\le4$. For positive $k$,
[d5.py](d5.py) enumerates compatible sets modulo signed coordinate
permutations. [d5.cpp](d5.cpp) branches on omitting each large head or
assigning one of its remaining slots, pruning incompatible assignments.

For $k=0$, 26 roots would give six sharing a signed axis by counting
incidences. Their secondary axes have at least three absolute values.
Roots on different secondary axes have positive product, so all six slots
lie on one line. Among six symbols at least two opposite pairs occur,
each requiring opposite secondary signs on one axis. Three secondary pairs
can occupy two or three opposite symbol pairs. Two pairs and two singles
occupy exactly two. This yields the three cases for $k=0$.

| Small heads | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Cases | 3 | 2 | 8 | 22 | 82 |
| Large heads at most | 25 | 19 | 14 | 8 | 6 |

Sum the three small counts and cap the sum of the large bounds at 40.
Maximizing over $5^3$ choices gives 46, attained by the existing witness.
Both obstructions depend on the indicated construction rules. They give
no global upper bound for either kissing number.
