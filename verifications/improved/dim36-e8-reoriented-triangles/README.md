# 546,456 kissing points in dimension 36

Changing the placement of equal roots in four E8 blocks gives a new 32-dimensional section with 424,640 points. It admits 7,516 products of three roots on the twelve lines of D4. With two more layers the construction improves the [previous 36D lower bound](../dim35-37-octad-rebuild/) of 538,136 by **8,320**.

| Part | Multiplicity | Points |
| --- | ---: | ---: |
| Axes and matched pairs of heavy labels | 4 × 240 + 90 × 256 | 24,000 |
| Triangles | 5,520 × 64 | 353,280 |
| Four roots | 2,960 × 16 | 47,360 |
| Three roots with both signs of a tail | 7,516 × 16 | 120,256 |
| One heavy label with a longer tail | 24 × 4 × 16 | 1,536 |
| Poles | 12 × 2 | 24 |
| **Total** | | **546,456** |

## Verification

Run the first command in this directory with Python 3.10+ and NumPy. It verifies the whole code in integer arithmetic. The commands with the export and C++ checker provide an independent check using only the coordinates. Use a fresh directory for the export.

```sh
python verify.py
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs points/d36.bin
```

[verify.py](verify.py) reconstructs the products from [d36.json](d36.json) and the [32D section parameters](../dim33-35-e8-packets/section.json). It uses the [packet verifier](../dim33-35-e8-packets/verify.py) for the local lift sets and their maxima. Within one product, changing a lift reduces the scalar product by at least 16. Between products the exact maximum is the sum of the four independent maxima and the actual tail product. The check covers all 23,726 products, including pairs with different tails. The [ledger](claims.json) records the counts.

[check_pairs.cpp](check_pairs.cpp) reads 546,456 consecutive rows of 36 signed bytes, with no header. Every row has squared norm 32. The maximum over **149,306,806,740** unordered pairs is 16. Exactly 802,096,512 pairs attain 16 and 273,228 are antipodal. Divide each row by the square root of 32 for unit vectors. OpenMP is optional. The SHA-256 digest of the exported file is `b1141d8fe31b02a699cb792d2a4e2c9efde51cffae7b472a9fab5e0869d1d9d8`.

## Changing the section

Use the [four-block alphabet](../dim32-34-four-e8-blocks/) with labels encoded as bytes. A root label $a=x+16s$ has $x\cdot s=1$ over the binary field. It supplies two opposite lifts of squared norm eight. A nonzero heavy label has $x\cdot s=0$ and supplies sixteen lifts of squared norm sixteen. Each product uses all independent lifts. Number the four positions from zero and write $\oplus$ for bitwise XOR.

Start with the [packet section](../dim33-35-e8-packets/). Leave the axes, the matched heavy labels and all triangles with distinct roots unchanged. Color the 120 root labels by the bit $f(a)$, one on the sixty bytes in `flip` and zero elsewhere. For each root $a$ and each position $i$, place the heavy label $x=a\bmod16$ at $i$. Place zero at $i\oplus1$ if $\lfloor i/2\rfloor=f(a)$ and at $i\oplus2$ otherwise. Both remaining positions receive $a$.

The coloring comes from a graph on root labels. Each old four-root word $(a,a,c,c)$ gives an edge between $a$ and $c$. The graph is bipartite. Of these 480 words keep the 240 with $f(a)=0$ and $f(c)=1$. All other four-root words remain. This moves 240 triangles, preserves their entire population and costs 3,840 points in the four-root layer.

## Filling the new positions

Use tails $u=2(e_j\pm e_i)$ in increasing order of $(i,j)$ with $0\le j<i<4$, plus before minus. For each line the certificate gives six-digit packet parameters and eight-digit individual words in hexadecimal. Each packet expands to eight words. Use both signs of $u$ on every word and include both poles with zero body and tail $\pm2u$.

* For a packet $(p,h,b)$ with $h\ge16$, apply the [original arrow rule](../dim33-35-e8-packets/#the-new-layers), including the half-turn.
* For $0<h<16$, take all eight root labels $a$ over $h$. Start from $(0,a,b,a)$ for $p=0$ or $(a,b,a,0)$ for $p=3$. Rotate the word by two positions exactly when $f(a)$ equals $p/3$. Use just that placement for each $a$. The change to the equal-root triangles makes these choices possible.
* Each individual word records four labels directly. The final lists contain 871 complete packets and 548 individual words.

The last layer uses the [three frames of D4](../../../research/dim36-40-block-rebuild-20261227/). For frame one take the eight signed coordinate vectors of length four. Frames two and three use all four entries of magnitude two with even and odd numbers of minus signs, respectively. For each tail in frame $k$ put heavy label $16k$ in one of the four blocks and zeros elsewhere.

## Search

The [earlier 36D experiment](../../../research/dim36-40-block-rebuild-20261227/) used 808 packets and eight individual words. The old rule allows at most 840 complete packets. Admitting the new packets raises the count of parameter pairs $(p,h)$ from 210 to 240. For fixed parameters the two outer roots can be identical across packets, so using both signs of every tail still requires mutually perpendicular lines. This gives a limit of 960 for complete packets under the new rule.

The search split the twelve lines into three sets of four mutually perpendicular lines. It found 468 packets with $p=3$. To obtain the other side, switch to $p=0$, interchange the line sets numbered $\{2,3,8,9\}$ and $\{4,5,6,7\}$ in the displayed order, and keep $\{0,1,10,11\}$ fixed. On the low nibbles of $h,b$ apply the binary linear map with images $(1,2,5,9)$ of $(1,2,4,8)$. On the high nibbles use its inverse transpose. Test compatibility of the two sides. This gave 936 packets, or 7,488 words. Run `python verify.py --seed` to reconstruct this intermediate 546,008-point code from the 468 entries in `seed` and check both configurations. A final search on individual words over outer low nibbles 2, 13 and 15 replaced 176 words by 204. Neither the search nor the packet limit establishes optimality for the resulting configuration.
