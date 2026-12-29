# When can a sixth sign bank fit in dimensions 36–46?

Keep the [five 40D banks](../../verifications/improved/dim38-40-two-projective-lines/) and append zero coordinates. Each bank consists of 131,072 vectors. Each vector has 32 nonzero entries, all of magnitude one. **The first dimension admitting even one additional vector of this form is 46.** In dimension 46 there are exactly **469,762,048** individually compatible vectors. Yet no sixth bank whose signs realize every pattern on any six of its 32 positions fits, even in dimension 46.

There is also a result allowing **all** the supports to change. In dimensions 36–39 at most one bank fits, and in dimensions 40–41 at most five fit. Here each bank can use any of the six rank-17 generator lists below, arbitrary permutations, arbitrary sign shifts and any choice of 32 axes. The bounds are attained. In 41D even five such banks and an arbitrary additional 32-sign vector are impossible.

These statements concern the signed layer alone. They do not impose any conditions from octads or roots. They leave unrestricted kissing numbers open.

## Replay

Run the following command here with Python 3.10+ and g++ supporting C++17. The optional argument controls the number of simultaneous helper processes and defaults to one. The verifier builds a helper in a temporary directory. It uses no numerical tolerances or external packages.

```sh
python3 -B verify.py --jobs 5
```

[verify.py](verify.py) uses the generators of the last dense row of [d37.json](../../verifications/improved/dim35-37-octad-rebuild/d37.json) and each of the five rows in [dense.json](../../verifications/improved/dim38-40-two-projective-lines/dense.json) under `banks40`. It checks that each code and its dual have minimum distance eight. The existing [40D checker](../../verifications/improved/dim38-40-two-projective-lines/verify.py) verifies the simultaneous five-bank construction attaining the bounds for 40D and 41D.

## Necessary conditions from a single bank

Write each sign as a bit. A bank is an affine translate of a binary linear code on its support. When a vector shares $32-t$ positions with the bank, its product with a member differing on $w$ shared signs is $32-t-2w$. Thus its restriction must have distance at least $\lceil(16-t)/2\rceil$ from the entire restricted bank.

[project.cpp](project.cpp) computes quotient distances using the images of the 32 standard basis vectors modulo the code. Processing each image $a$ replaces each distance $d(x)$ by the minimum of $d(x)$ and $1+d(x+a)$. In-place updates work because the map pairs $x$ with $x+a$. The six covering radii equal six.

To test a distance threshold, form the set $F$ of syndromes at or above the threshold. On deleting a position with image $a$, either sign on it can be used to minimize distance. Hence the new set is $F\cap(F+a)$. The search visits increasing sequences of deleted positions, stopping on an empty set.

* At threshold six no single deletion survives. At threshold five no five deletions survive. These two tests also pass for the second-order Reed–Muller code RM(2,5). Together with the covering radius they rule out $0\le t\le7$.
* For each rank-17 list exactly 88 eight-deletions survive threshold four. Among their unordered pairs, 1,092 have intersection zero, 1,776 have intersection two and 960 have intersection four. Nine deletions cannot survive threshold four, as otherwise two of their eight-subsets would survive with intersection seven.

For $d<40$ two supports necessarily overlap in more than 24 coordinates. In 40D the omitted octets must be disjoint, giving the claimed bounds.

### Moving all the banks in 41D

Suppose there are six supports, at least five carrying entire rank-17 banks as specified above. Write $B_i$ for their nine omitted coordinates. Each pair of omitted sets intersects in at most one coordinate. If three sets pairwise intersect, they must share the same coordinate. Indeed choose a full bank $i$ among the three. The two projections $B_j\setminus B_i$ and $B_k\setminus B_i$ are admissible eight-deletions for this bank. Three different intersection coordinates would give intersection size one between the projections.

For each coordinate omitted by $m>0$ sets, join the corresponding vertices by a star with $m-1$ edges. No edge is repeated and no triangle is possible. Any triangle would come entirely from the star of one common coordinate. The graph has at least $6\cdot9-41=13$ edges, exceeding the triangle-free maximum of nine on six vertices. This proves the 41D claim.

## Exact count with the five banks fixed

Use the original five consecutive octets, in order. Bank $i$ is zero on octet $i$. Let $u$ count the new coordinates used by a candidate and let $x_i$ count omissions on the old octet $i$. Then $\sum x_i=8+u$, $t_i=8+u-x_i$ and $x_i\le u$. We can skip $t_i=9$. For $t_i=8$ the 88 masks distribute as four whole octets and 84 masks split 4+4 across two octets. These facts exclude $u\le3$. For $u\le1$ the sum is impossible. For $u=2,3$ some $x_i=u$ is required, while no remaining octet could supply four omissions.

The verifier enumerates all profiles for $4\le u\le6$. For $t_i=10$ it tests all ten-deletions with at most six positions per octet. Each bank allows 43,280 of 64,446,368. If no size eight or ten occurs, the only possible profile up to order is $(2,3,3,3,3)$. A bank with $x_i=3$ then requires eleven deletions with at most three positions per octet. None of the 19,668,992 choices works for any bank.

For these larger projections the helper quotients out each deleted column, removing one pivot bit whenever independent. In this smaller quotient, a candidate syndrome must avoid every sum of fewer than the required number of columns. The C++ routine checks existence for each bank in isolation. The Python program combines masks by requiring equality on all shared octets, using size ten whenever present and otherwise size eight. The helper rechecks all five projected distances on each resulting mask.

| New axes used | Joined masks | Pass five separate distance tests | Admit simultaneous signs |
|---:|---:|---:|---:|
| 4 | 128 | 128 | 0 |
| 5 | 1,344 | 0 | 0 |
| 6 | 3,001,928 | 12,832 | 56 |

For every mask passing separately the verifier computes new parity checks directly on the projected generators. It lists every allowed syndrome after accounting for the five sign shifts. Each choice of right sides gives a linear system on the candidate signs. Consistent systems are disjoint, since a vector determines its five syndromes. A system of rank $r$ contributes $2^{32-r}$ vectors including the free new signs.

| Number of supports in 46D | Compatible signings per support |
|---:|---:|
| 16 | 4,194,304 |
| 32 | 8,388,608 |
| 8 | 16,777,216 |

An example uses all six new axes with positive signs. On the first 40 axes omit mask `0x21e1e1e100` and take negatives on mask `0xc004000080`, with the first axis in the least significant bit. The verifier checks the 655,360 products directly. The five maxima are 14, 16, 16, 16 and 16.

These counts test each candidate against the original banks. Two candidates can conflict with one another.

### Why none of the 56 supports can carry another such bank

For each support, elimination has the same coefficient rows for every successful choice of right sides. Sum any subset of these rows. The resulting parity is fixed across all admissible vectors exactly when all the corresponding right sides agree. The verifier enumerates the row space. The shortest nonzero fixed parity has weight four for 40 supports and weight six for the other 16.

In a linear code whose dual has minimum distance eight, all projections onto at most seven positions are surjective. A proper projected subspace would give a nonzero dual check on these positions. Translation and permutation preserve surjectivity. Thus none of the six codes or RM(2,5) can serve as a sixth bank. The same obstruction applies to any nonlinear bank on one support realizing all six-position patterns.
