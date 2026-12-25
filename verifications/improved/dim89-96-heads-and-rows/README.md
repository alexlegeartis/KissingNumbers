# Eight lower bounds for kissing numbers in dimensions 89–96

The comparison uses [Kravatskiy's table of 25 December 2026](https://github.com/alexlegeartis/KissingNumbers/tree/2e19e6ec44bdaf59193d0971c309221244b42fcf). The table already marked all eight earlier results as best among its reviewed sources. Global priority and optimality remain open.

| Dimension | Earlier bound | New lower bound | Gain |
|---:|---:|---:|---:|
| 89 | 15,185,856,402 | **15,185,911,314** | +54,912 |
| 90 | 21,956,424,500 | **21,956,429,442** | +4,942 |
| 91 | 25,923,339,088 | **25,923,534,172** | +195,084 |
| 92 | 34,513,273,680 | **34,513,590,376** | +316,696 |
| 93 | 49,546,480,216 | **49,546,830,840** | +350,624 |
| 94 | 74,147,571,308 | **74,152,918,264** | +5,346,956 |
| 95 | 117,097,244,644 | **117,102,591,600** | +5,346,956 |
| 96 | 209,300,845,920 | **209,304,070,176** | +3,224,256 |

## Changes

* **89, 91–93.** Use three different frames of the 24-cell in each of three four-dimensional blocks. Further coordinates contribute four units of squared norm. The sign of their inner product allows overlapping triples to be reused. In 93D this requires deleting 1,760 mixed roots.
* **90.** Each shortened ternary word can carry several constant phases. For 859 words all three phases fit. Checking the old shifts together gives 4,660 antipodal pairs in place of 2,189.
* **94–96.** Removing all roots internal to a group permits several axis rows in the same group. Pack whole row families first, then fill unoccupied four-subsets. In 94–95D six extra axes let one inner code grow to 206 words.

## Replay

Run the following command here with Python 3.10+ and a C++17 compiler. The default compiler is g++, configurable via CXX. The replay works offline with the Python standard library.

```sh
python3 -B verify.py
```

Optionally compare all inputs against the source files in a local clone of the reference revision.

```sh
python3 -B verify.py --repo /path/to/KissingNumbers
```

[PROOF.md](PROOF.md) gives the formulas, proofs, file formats and predecessor constructions. In [claims.json](claims.json), `base` identifies the construction before the layer replacement and `comparison` gives the earlier published bound. The [witness](witness/) and [qr90](qr90/) directories contain the finite sets used in the replay. The 90D module [qr90/__init__.py](qr90/__init__.py) contains the [qr90/run.py](qr90/run.py) driver.

The checks cover the new pairs and all interactions with retained point types, either directly or through uniform bounds. Geometry and counts of unchanged layers and the underlying coding theorems are inherited from the cited certificates.

The input data, original phase data and basis of qr90/verify.cpp come from KissingNumbers. See [LICENSE.upstream](LICENSE.upstream).
