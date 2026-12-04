# 662,540 kissing directions in dimension 38

This construction improves the **662,524** comparison in [Henry Cohn’s table](https://cohn.mit.edu/kissing-numbers/) by **16**. Keep the four dense square cosets of the [earlier 38D construction](../dim38-binary-square-cosets-660280/) and all 3,106 octad supports in [Philip Carder’s weight-eight code](https://aeb.win.tue.nl/codes/cwc/d8/a38.8.8.3106H). Replace 112 signed roots with 128 signed stars. No dense direction, octad support, or octad sign row is removed.

| Layer | Directions |
| --- | ---: |
| Four binary square cosets | 262,144 |
| Even-signed octads from Carder’s supports | 397,568 |
| Signed two-coordinate roots | 2,700 |
| Signed stars | 128 |
| **Total** | **662,540** |

## Construction

Coordinates are numbered 0–37. The rays need not have the same raw norm. Normalize each separately. All octads, roots and stars have raw squared norm 8. An octad has eight entries of magnitude 1 with even sign parity. A root has two entries of magnitude 2. A star has a center of magnitude 2 and four leaves of magnitude 1.

[The star witness](star_banks.json) stores sixteen rows of `[center, leaf_mask, center_negative, leaf_negative_parity]`. Each row represents eight stars with the indicated center sign and all leaf signings of the indicated parity. A star excludes exactly four signed roots, one for each center–leaf pair when both root signs match the star. The sixteen banks use only 112 distinct roots rather than 128 because some are excluded from both endpoints. Keep every other root. Each star’s unsigned load on every octad is at most four, and the maximum product between distinct stars is four. Root–root and root–octad products are at most four by their coordinate shapes. The octad supports meet in at most four positions, and distinct rows on the same octad differ in at least two signs.

The dense layer uses four affine copies of a binary [36,16,10] code from [Grassl’s code tables](https://www.codetables.de/BKLC/BKLC.php?q=2&n=36&k=16). A dense row of raw squared norm 40 has 36 body entries of magnitude 1 and two head entries of magnitude √2. The coset representatives `0`, `a`, `b`, `a XOR b` are respectively tagged with heads `++`, `−+`, `+−`, `−−`. The exact body distance minima for differences within one coset, across the two types of square edges, and on a diagonal are 10, 8, 8, and 6. These are sufficient for dense–dense products at most 20. The respective dense–octad, dense–star and dense–root products are at most `6 + 2√2`, `3 + 3√2` and `4√2`, each below the mixed threshold √80. These bounds do not depend on the body’s signs or the choice of spare coordinates.

## Replay

Python 3.10 or later, standard library only. The original Brouwer table payload is an external input, pinned by SHA-256, so the certificate uses Carder’s actual code rather than an untracked copy.

```sh
python verify.py --download
# Or, with the original public file already downloaded:
python verify.py /path/to/a38.8.8.3106H
```

The verifier directly checks each support pair, each sparse compatibility condition, the full binary span, and each required coset minimum. The replay does not use a solver. A signed-star conflict graph with root charges found the exchange, and removing banks that had zero marginal gain reduced the witness to sixteen eight-star banks. This is a lower bound, not an optimality claim.
