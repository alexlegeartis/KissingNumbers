# 547,416 kissing points in dimension 36

Changing the placement of equal roots in four E8 blocks and trimming four triangle products gives a 32-dimensional section with 424,512 points. It admits 7,584 products of three roots on the twelve lines of D4. With two more layers the construction improves the [previous 36D lower bound](../dim35-37-octad-rebuild/) of 538,136 by **9,280**.

| Part | Multiplicity | Points |
| --- | ---: | ---: |
| Axes and matched pairs of heavy labels | 4 × 240 + 90 × 256 | 24,000 |
| Triangles | 5,516 × 64 + 4 × 32 | 353,152 |
| Four roots | 2,960 × 16 | 47,360 |
| Three roots with both signs of a tail | 7,584 × 16 | 121,344 |
| One heavy label with a longer tail | 24 × 4 × 16 | 1,536 |
| Poles | 12 × 2 | 24 |
| **Total** | | **547,416** |

## Verification

Run the first command in this directory with Python 3.10+ and NumPy. It verifies the whole code in integer arithmetic. The commands with the export and C++ checker provide an independent check using only the coordinates. Use a fresh directory for the export.

```sh
python verify.py
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs points/d36.bin
```

[verify.py](verify.py) reconstructs the products from [d36.json](d36.json) and the [32D section parameters](../dim33-35-e8-packets/section.json). It uses the [packet verifier](../dim33-35-e8-packets/verify.py) for the local lift sets and their maxima. Within one product, changing a lift reduces the scalar product by at least 16. Between products the exact maximum is the sum of the four independent maxima and the actual tail product. The check covers all 23,862 final products, including pairs with different tails. It first verifies the 23,830 original products. Four are restricted to subsets. It checks all 32 added products against each other and uses the restricted local maxima for their comparisons with the original products. The [ledger](claims.json) records the counts.

[check_pairs.cpp](check_pairs.cpp) reads 547,416 consecutive rows of 36 signed bytes, with no header. Every row has squared norm 32. The maximum over **149,831,864,820** unordered pairs is 16. Exactly 802,959,648 pairs attain 16 and 273,708 are antipodal. Divide each row by the square root of 32 for unit vectors. OpenMP is optional. The SHA-256 digest of the exported file is `d88ad05cf4ae38a4423571296c0ea4b82737ca6ca2acdbf4cad77e8a25375f63`.

## Changing the section

Use the [four-block alphabet](../dim32-34-four-e8-blocks/) with labels encoded as bytes. A root label $a=x+16s$ has $x\cdot s=1$ over the binary field. It supplies two opposite lifts of squared norm eight. A nonzero heavy label has $x\cdot s=0$ and supplies sixteen lifts of squared norm sixteen. Each product uses all independent lifts. Number the four positions from zero and write $\oplus$ for bitwise XOR.

Start with the [packet section](../dim33-35-e8-packets/). Initially leave the axes, the matched heavy labels and all triangles with distinct roots unchanged. Color the 120 root labels by the bit $f(a)$, one on the sixty bytes in `flip` and zero elsewhere. For each root $a$ and each position $i$, place the heavy label $x=a\bmod16$ at $i$. Place zero at $i\oplus1$ if $\lfloor i/2\rfloor=f(a)$ and at $i\oplus2$ otherwise. Both remaining positions receive $a$.

The coloring comes from a graph on root labels. Each old four-root word $(a,a,c,c)$ gives an edge between $a$ and $c$. The graph is bipartite. Of these 480 words keep the 240 with $f(a)=0$ and $f(c)=1$. All other four-root words remain. This moves 240 triangles, preserves their entire population and costs 3,840 points in the four-root layer.

## Filling the new positions

Use tails $u=2(e_j\pm e_i)$ in increasing order of $(i,j)$ with $0\le j<i<4$, plus before minus. The certificate gives six-digit packet parameters and eight-digit template words in hexadecimal. Each packet expands to eight words. Use both signs of $u$ on every word and include both poles with zero body and tail $\pm2u$.

* For a packet $(p,h,b)$ with $h\ge16$, apply the [original arrow rule](../dim33-35-e8-packets/#the-new-layers), including the half-turn.
* For $0<h<16$, take all eight root labels $a$ over $h$. Start from $(0,a,b,a)$ for $p=0$ or $(a,b,a,0)$ for $p=3$. Rotate the word by two positions exactly when $f(a)$ equals $p/3$. Use just that placement for each $a$. The change to the equal-root triangles makes these choices possible.
* Each template records four labels. Before the final exchange there are 768 complete packets and 1,424 words obtained from 356 templates.

The last layer uses the [three frames of D4](../../../research/dim36-40-block-rebuild-20261227/). For frame one take the eight signed coordinate vectors of length four. Frames two and three use all four entries of magnitude two with even and odd numbers of minus signs, respectively. For each tail in frame $k$ put heavy label $16k$ in one of the four blocks and zeros elsewhere.

## Search

The [earlier 36D experiment](../../../research/dim36-40-block-rebuild-20261227/) used 808 packets and eight individual words. The old rule allows at most 840 complete packets. Admitting the new packets raises the count of parameter pairs $(p,h)$ from 210 to 240. For fixed parameters the two outer roots can be identical across packets, so using both signs of every tail still requires mutually perpendicular lines. This gives a limit of 960 for complete packets under the new rule.

The search split the twelve lines into three sets of four mutually perpendicular lines. It found 468 packets with $p=3$. To obtain the other side, switch to $p=0$, interchange the line sets numbered $\{2,3,8,9\}$ and $\{4,5,6,7\}$ in the displayed order, and keep $\{0,1,10,11\}$ fixed. On the low nibbles of $h,b$ apply the binary linear map with images $(1,2,5,9)$ of $(1,2,4,8)$. On the high nibbles use its inverse transpose. Test compatibility of the two sides. This gave 936 packets, or 7,488 words. Run `python verify.py --seed` to reconstruct this intermediate 546,008-point code from the 468 entries in `seed` and check both configurations.

### Rebuilding all triples over three low nibbles

The [first version](https://github.com/alexlegeartis/KissingNumbers/tree/5d00e76e6b9d9dabf4166b4abba1a95277558376/verifications/improved/dim36-e8-reoriented-triangles) reached 546,456. Changing two connected components of the coloring graph and reassigning some triples raised this to [546,904](https://github.com/alexlegeartis/KissingNumbers/tree/542b0c14fb975c59ae6a5799a64b87df2d69e887/verifications/improved/dim36-e8-reoriented-triangles). The current code keeps that coloring. The verifier uses it for the seed and the result.

Number the lines from zero. Write a word cyclically from its missing block $m$ as $(0,a,b,c)$. From the 936 seed packets remove every one with $h\bmod16$ in $\{2,13,15\}$. This leaves 768 packets, or 6,144 words. Rebuild the removed part from the two lists in `templates`. They give words for lines 2 and 3. Each has $a\bmod16=c\bmod16$ in the removed set.

For each listed word on line $j$ include four words as follows.

| Line | Operation |
| ---: | --- |
| $j$ | Use the listed word. |
| $j+2$ | Cyclically shift all four blocks one place to the right. |
| $j+6$ | Replace the middle root $b$ by $b\oplus192$. |
| $j+4$ | Apply the same replacement and shift the blocks one place to the right. |

The constant 192 adds the high nibble 12. It is perpendicular over the binary field to every low nibble used in this part, so the replacement preserves the root condition. We checked compatibility of the copies with each other and with the rest of the configuration.

For discovery, take all allowed outer pairs in each of the three fibers, with the packet orientation and equal-pair rule. Test middle roots with low nibbles in $\{1,3,12,13,14\}$ and with $b$ and $b\oplus h$ both roots, where $h=(a\bmod16)\oplus a\oplus c$. For a fixed missing block use a graph with one vertex per candidate on line 2 or 3. Compare the candidate and its copy with changed middle root against both copies of every other candidate. Join vertices whenever the maximum body product plus the absolute tail product exceeds 16. A search exchanging conflicting vertices found independent sets of sizes 192 and 164 for missing blocks 0 and 2. The two sets put 96 and 82 words, respectively, on each of lines 2 and 3.

In the [547,288-point construction](https://github.com/alexlegeartis/KissingNumbers/tree/762e5f310f1e78264a707dfb2569b141d9c0a32d/verifications/improved/dim36-e8-reoriented-triangles), the four copies give $4(192+164)=1424$ words. Lines 0, 1, 10 and 11 each carry 512 words and the other eight lines each carry 690. Against the 546,008-point seed this exchange removes 960 words and adds 1,040. Against the preceding 546,904-point code it removes 956 and adds 980, gaining $24\cdot16=384$ points. This is a lower bound. The limit on the packet count applies only to complete packets.

### Trimming four triangle products

Apply the [partial triangle idea](../dim33-35-e8-partial-triangles/) to the 547,288-point code. In each of the following four products keep all root signs and just eight of the sixteen lifts of heavy label `cd` (205). Indices are hexadecimal digits starting at zero in the [existing alphabet order](../dim32-34-four-e8-blocks/verify.py). Each list is closed under negation.

| Products | Heavy indices retained |
| --- | --- |
| `cddd001d`, `1dcddd00` | `036789cf` |
| `cd8d004d`, `4dcd8d00` | `1245abde` |

For discovery, keep all current triples and four-root words. Test new triples against them and against the equal-root triangles. For each survivor record which heavy lifts of the remaining triangle products would violate the product bound. Several candidates on different tail lines exclude the same antipodal pairs. Taking them together makes the exchange profitable.

Read the sixteen words in `add` by line, using both signs of each tail. Lines 2 through 9 now have 692 words each. The four restrictions cost $4\cdot8\cdot2^2=128$ points, while the new words give $16\cdot2^4=256$. This brings the total to **547,416**.
