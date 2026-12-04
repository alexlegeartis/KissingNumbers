# An antipodal doubling test for the 40D QR layer

No kissing lower bound changes. This test concerns the 589,824-point dense layer of the 40D construction, with the original all-plus row present. Its 40-dimensional sign words are the projections of the binary QR48 words whose eight marked bits have weight at most one. The layer appears in the [40D central-split construction](../../verifications/improved/dim40-qr-central-split/) and in Carder's [1,139,175-point construction](../carder/zenodo-24619144/). In both kissing witnesses the all-plus row is replaced by forty daughters.

## Exact exchange obstruction

Choose any head coordinate set of one of the following widths. Fix any one incumbent prefix bank, specifying both the eight marked bits and all the head bits. Keep the unweighted sign body on the other coordinates. Over any subset of the bank's bodies, try to insert two opposite head directions per body, with independent head amplitudes and directions for each body. Squared radii refer to body entries of magnitude one. Either amplitude may be zero, provided the resulting two directions are distinct.

| Head width | Maximum squared radius of each head | Coordinate sets tested | Sets needing a frame test |
|---:|---:|---:|---:|
| 6 | 14 | 3,838,380 | 0 |
| 7 | 221/20 | 18,643,560 | 0 |
| 8 | 16 | 76,904,685 | 2 |
| 9 | 13 | 273,438,880 | 0 |

Every such doubling forces removal of at least two incumbent dense rows per doubled body, counted without overlap. This holds even before testing the new points against each other or the sparse layers. It does not cover non-antipodal head pairs, simultaneous double exchanges starting from several prefix banks, changed bodies, or another marked cut.

## Proof and replay

Write \(b=40-h\) for the body width. A new point with head \(z\) and an old QR sign point make an angle of at least 60 degrees precisely when their raw dot product is at most \(\sqrt{10(b+\|z\|^2)}\). For each doubled body the old row over that body must go. One of the opposite head directions has nonnegative dot product with its old head, so the raw product is at least \(b\), already over the limit for all four radius caps.

Translate the source QR word by a QR48 dodecad. The allowed marked differences are precisely those for which the new marked word is still zero or a singleton. If the dodecad has \(m\) marked positions and \(\ell\) head positions, the body distance is \(d=12-m-\ell\). The raw body product is \(b-2d\). It already exceeds the threshold, irrespective of how the opposite pair is oriented, if \(d\le6\) for head widths 6 and 7 or \(d\le5\) for head widths 8 and 9.

The checker generates all 17,296 dodecads of QR48 and labels each subset of the 40 projected coordinates that can witness those overlaps. It enumerates every head set and all nine choices of the original marked bits. Only two head/tag choices survive the direct test, both at width eight. On each, collect one QR difference per distinct head sign pattern at body distance six. The patterns give a sign matrix \(A\). With the radii \(\rho,\sigma\le4\), retaining every corresponding old row requires each coordinate of \(Au\), for the unit head direction \(u\), to be at most \(23/48\) in absolute value. Indeed each relevant sign tests one of the opposite directions at its corresponding radius, and \((\sqrt{10(32+\rho^2)}-20)/\rho\) is increasing and less than \(23/48\) for \(0<\rho\le4\). Radius zero makes the body product 20 already too large. For the two exceptions \(A\) has 111 and 63 rows, with exact diagonal-dominance lower bounds 26 and 32 on \(A^T A\). Both exceed the row count times \((23/48)^2\). Thus at least one of these old rows must go.

The charges do not collide even for row-dependent choices. In the direct cases choose the same qualifying dodecad for every doubled body. Translation by a fixed difference is injective, and the translated rows live in a different prefix bank. In the two frame exceptions choose one fixed QR difference per head sign pattern. Different patterns land in different prefix banks, and within any one pattern the translation is injective. The forced rows over the original bodies are disjoint from all these translated charges.

From the repository root, on an x86-64 host with BMI2, C++20 and OpenMP:

```sh
taskset -c 0-126 g++ -std=c++20 -O3 -march=native -fopenmp \
  research/dim40-antipodal-bank-exchange-20261204/verify.cpp -o /tmp/qr40-antipodal-verify
taskset -c 0-126 /tmp/qr40-antipodal-verify 24
```

The computation uses integer combinadic ranks, shell weights, and integer matrix certificates. It needs no witness download or numerical optimization.
