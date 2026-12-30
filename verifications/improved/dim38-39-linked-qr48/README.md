# Centered QR48 layers and 1,017,236 kissing points in 39 dimensions

A common rule for the eight shared QR48 classes preserves **775,548** points in 38D. In 39D a double circulant adds **1,024** points to the [previous 1,016,212](../dim38-39-dodecad/). Every new point has 552 contacts with the dense layer. Both the added count and the contact degree attain sharp bounds for the specified support and fixed background below.

| Dimension | Dense words | Even octads | Roots | Added | Total |
|---|---:|---:|---:|---:|---:|
| 38 | 40 × 8,192 | 3,477 × 128 | 2,812 | 0 | 775,548 |
| 39 | 56 × 8,192 | 4,332 × 128 | 2,964 | 1,024 | 1,017,236 |

## Reproduce the points

[verify.py](verify.py) needs Python 3.10+ and the standard library. Run it here. It reuses the [dodecad shortening](../dim38-39-dodecad/verify.py) and the [projective supports](../dim38-40-two-projective-lines/verify.py). The optional export checks the hashes in [claims.json](claims.json). The independent [pairs.cpp](pairs.cpp) replay uses integers and exact arithmetic in $\mathbb Q(\sqrt{170})$.

```sh
python3 verify.py --export work
g++ -std=c++20 -O3 -fopenmp pairs.cpp -o work/pairs
OMP_NUM_THREADS=8 work/pairs work
```

| File | Unordered pairs | Contacts |
|---|---:|---:|
| `d38.bin` | 300,736,962,378 | 582,476,768 |
| `d39.bin` | 517,384,031,230 | 847,105,224 |

Read each row as 38 or 39 signed bytes with no header. Only in `d39.bin`, **multiply the last three entries of each of the last 1,024 rows** by $t=(14-\sqrt{170})/13$ before normalizing. The first of those rows has zero-based index 1,016,212. Normalize each row separately.

## The centered construction

Write $k=d-36$. The binary code $K$ on the unmarked positions has 8,192 words and minimum distance 12. Take the same translates as in the dodecad construction. Tail vectors are $\pm2u_i$ for an orthonormal basis. In 38D use $(3,4)/5,(-4,3)/5$. In 39D use the rows of $2J/3-I$ with $J$ the all-ones matrix.

For each $0\le i<k$ and $4\le j<12$, give mark $e_i+e_j$ head $2u_i$. Flip all four low bits to obtain the mark with opposite head. The eight remaining marks are the even four-bit patterns. Give them $2u_0$ when their Hamming distance to $e_0$ is one and $-2u_0$ otherwise. This balances opposite heads and preserves the 36-bit bodies. The checker computes the actual minimum distances between translates and tests all dense, sparse and mixed inequalities.

In 39D relabel the first 20 positions of the projective construction with the sorted union of the following two lists. Assign the remaining positions in increasing order.

```text
X = (26,14, 8,27,25, 4, 1, 3,22, 5)
Y = (19,20,34,16,33,10,18,23,31,12)
```

Over $\mathbb F_2[z]/(z^{10}-1)$ take every $x$ and form
$$
y=(1+z+z^2+z^3+z^5)x+1+z^3+z^6 .
$$
Use the coefficients in increasing degree as negative-sign bits on $X$ and $Y$, with zeros on the other 16 body sites. Let $\epsilon$ consist of the signs at $Y_0,Y_3,Y_6$. The last three entries are $v=t\sum_i\epsilon_i u_i$. Squared norms are $20+3t^2$ for the added points, 40 for dense words and 8 for sparse words, before the common integer scaling in the export.

The sign distance within the new layer is at least six. Its internal products are at most $8+3t^2<10$. An octad meets at most six body sites, so its product is at most $6+3t<\sqrt{40}$, and a root gives at most four. The nearest dense body distance is three for each head. Since $(14+2t)^2=10(20+3t^2)$, one head of each opposite pair gives equality at distance three. The three multiplicities are 240, 156 and 156.

## An exact bound on this extension

Keep the 1,016,212 centered points fixed. Allow arbitrary signs on the same 20 sites, zeros on the remaining 16 body sites and an independent real vector $v$ on the last three sites of every added point. Repetition of the sign word is initially allowed.

Let $a\ge b\ge c$ be the coordinate magnitudes of $v$, $r=\|v\|$ and $D=\sqrt{40+2r^2}$. The roots give $2(a+b)\le D$. For each tail position there are 48 octads meeting six body sites and that tail position alone among the last three. Their eighth position is zero in the candidate and can absorb parity. Thus $6+a\le D$.

Squaring the first inequality gives $2a^2+8ab+2b^2-2c^2\le40$, hence $a\le\sqrt{20}$ and $b\le2$. Now $12a-a^2-4\le2(b^2+c^2)\le16$ gives $a\le2$. Also $(6+a)^2\le40+6a^2$ gives $(5a-2)(a-2)\ge0$. This leaves $a\le2/5$ or $a=b=c=2$.

The projection $P$ of $K$ to the 20 sites has 4,096 words. Translation by $P$ preserves each projected dense coset with multiplicity two. The function `coset_distances` computes the minimum distance in each of the 256 cosets by adjoining one binary coordinate at a time. For all eight corners $(\pm2,\pm2,\pm2)$ and all cosets it finds a dense product exceeding $\sqrt{320}$, ruling out the second case.

Now $r\le2\sqrt3/5$. Distance at most two to a projected dense word would give product at least $16-2r>\sqrt{200+10r^2}$. The only coset at distance at least three from all projections is $200+P$, with decimal mask 200 on the ordered sites. Each head attains distance three. The coset has constant parity. At sign distance at most four the product is at least $12-12/25>(20+12/25)/2$. The masks 480 and 4800 span a plane in $P$ whose three nonzero words have weight four. Its translates partition the allowed coset into **1,024 quartets** with at most one point per quartet.

Finally put $w=r/\sqrt3$. Some $u_i$ component has magnitude at least $w$, so $14+2w\le\sqrt{200+30w^2}$. This gives $13w^2-28w+2\ge0$ and $w\le2/5$, hence $w\le t$. No contact is possible with a sparse word, another added point or a dense word at distance greater than three. For each of the three axes at most one head sign yields equality. The contact degree is therefore at most **552**, attained by every row above. This bound concerns the specified extension only.
