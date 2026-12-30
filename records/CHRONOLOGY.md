# A history of kissing number lower bounds, 1–96D

Through 30 December 2026 &emsp; [All dimensions](#dimension-index) &emsp; [Source notes](#source-notes) &emsp; [Full data](chronology.csv) &emsp; [The 2026 race](README.md#spheres-added) &emsp; [Upper bounds](UPPER.md)

The question asks how many non-overlapping unit spheres can touch one central sphere. A configuration of N points with pairwise angles at least 60° proves **τ(d) ≥ N**. An improvement to a packing density or an upper bound does not raise this number.

## Reading the chronology

Select a dimension below. Each row of its history starts at the preceding bound, including the transition into the repository on 30 August 2026. A later source may recover an old result, or announce a value already surpassed elsewhere. The [CSV](chronology.csv) retains these comparisons and withdrawals without advancing the bound.

* **Construction** dates the object giving the lower bound. The numerical count may have appeared later. **Publication** uses the first located paper or preprint for the listed step. **Report** may be a communication described by a subsequent paper.
* **Documented** dates the source confirming the count. The first result may be older. The year or month is left at its known precision. Entries from one release can show successive stages of its argument. When one paper compares several methods on the same date, the order shows how much each method achieves. It need not reflect the order in which the authors obtained their results.
* **Inputs** dates the ingredients of a retrospective calculation. **Cutoff** identifies the comparison date for the [October review of 96D](#ers96). These rows are never credited to an author as discoveries. A dash in the first date column denotes an undated elementary example.

This is a sourced reconstruction. For many high dimensions no dedicated early table entry was found. The direct sums below make the intervening comparisons explicit. A gap in the bibliography is not proof that no better construction existed.

## Landmarks

* **1611–1877.** [Kepler](#kepler) counted six in the plane and twelve in space. [Newton and Gregory](#newton) discussed whether a thirteenth would fit in 1694. [Schläfli’s 24-cell](#cell) and the [Korkine–Zolotareff lattices](#kz) supply the classical configurations through 9D. [Cross-polytopes](#cross) and the [Aₙ](#an) and [Dₙ](#dn) families give a starting sequence through 96D.
* **1946–1971.** The [1953 covering argument](#cap) supplies early finite bounds in 43–96D. In [24D](README.md#24d) Leech went from 98,256 in 1964 to 196,560 in 1967. In [48D](README.md#48d) Leech and Sloane reported 52,416,000 in 1971.
* **1982–2001.** [Laminated lattices](#cs) set the 25–31D comparisons. [Ericson and Zinoviev](#ez) preceded [Edel, Rains and Sloane](#ers) in 40D and 64D. The [nonlinear Golay lift](#z8) later changed the comparisons in 90–96D.
* **2010–2025.** [Nebe’s 72D lattice](#g72) gives the large inherited bounds above 72D. It also makes [Chua’s conditional 2001 count in 71D](#chua) applicable. [25D](README.md#25d) illustrates the progression from laminated lattices through Cohn and collaborators, Kallal–Kan–Wang and PackingStar. In [31D](README.md#31d) [PackingStar v1](#ps1) reported 238,078.
* **2026.** [PackingStar v2](#ps2) raised the 31D count to 238,350. [43D](README.md#43d) shows why preprint versions matter. The earlier 2,060,399 step lies between the code bound and the later enumeration of a 1982 cross-section. For the subsequent race see [attribution and corrections](SOURCES.md).

## Dimension index

The second column links to the earliest direct source located for each dimension. In **43 dimensions** the pre-race portion relies entirely on deductions. For these rows, *Derived only* is followed by the first non-withdrawn race report we found, even if it fell below a reconstructed comparison. The last column gives the current endpoint of the same chain.

| Dimension | Earlier evidence or first race report | Before the race | Latest lower bound |
|--:|:--|--:|--:|
| [1D](README.md#1d) | [John Leech](#tab64)<br>Documented 1964 | 2 | [**2**](README.md#1d) |
| [2D](README.md#2d) | [Johannes Kepler](#kepler)<br>1611 | 6 | [**6**](README.md#2d) |
| [3D](README.md#3d) | [Johannes Kepler](#kepler)<br>1611 | 12 | [**12**](README.md#3d) |
| [4D](README.md#4d) | [Ludwig Schläfli](#cell)<br>1852 | 24 | [**24**](README.md#4d) |
| [5D](README.md#5d) | [Korkine & Zolotareff](#kz)<br>1873 | 40 | [**40**](README.md#5d) |
| [6D](README.md#6d) | [Korkine & Zolotareff](#kz)<br>1873 | 72 | [**72**](README.md#6d) |
| [7D](README.md#7d) | [Korkine & Zolotareff](#kz)<br>1873 | 126 | [**126**](README.md#7d) |
| [8D](README.md#8d) | [Korkine & Zolotareff](#kz)<br>1873 | 240 | [**240**](README.md#8d) |
| [9D](README.md#9d) | [Korkine & Zolotareff](#kz)<br>1873 | 306 | [**306**](README.md#9d) |
| [10D](README.md#10d) | [T. W. Chaundy](#chaundy)<br>1946 | 510 | [**510**](README.md#10d) |
| [11D](README.md#11d) | [E. S. Barnes](#barnes)<br>1959 | 604 | [**604**](README.md#11d) |
| [12D](README.md#12d) | [Coxeter & Todd](#ct)<br>1953 | 841 | [**841**](README.md#12d) |
| [13D](README.md#13d) | [John Leech](#l64)<br>1964 | 1,154 | [**1,154**](README.md#13d) |
| [14D](README.md#14d) | [John Leech](#l64)<br>1964 | 1,932 | [**1,932**](README.md#14d) |
| [15D](README.md#15d) | [John Leech](#l64)<br>1964 | 2,564 | [**2,564**](README.md#15d) |
| [16D](README.md#16d) | [Barnes & Wall](#bw)<br>1959 | 4,320 | [**4,320**](README.md#16d) |
| [17D](README.md#17d) | [John Leech](#l64)<br>1964 | 5,730 | [**5,730**](README.md#17d) |
| [18D](README.md#18d) | [John Leech](#l64)<br>1964 | 7,654 | [**8,358**](README.md#18d) |
| [19D](README.md#19d) | [John Leech](#l64)<br>1964 | 11,948 | [**12,460**](README.md#19d) |
| [20D](README.md#20d) | [John Leech](#l64)<br>1964 | 19,448 | [**19,448**](README.md#20d) |
| [21D](README.md#21d) | [John Leech](#l64)<br>1964 | 29,768 | [**31,560**](README.md#21d) |
| [22D](README.md#22d) | [John Leech](#l64)<br>1964 | 49,896 | [**49,896**](README.md#22d) |
| [23D](README.md#23d) | [John Leech](#l64)<br>1964 | 93,150 | [**93,150**](README.md#23d) |
| [24D](README.md#24d) | [John Leech](#l64)<br>1964 | 196,560 | [**196,560**](README.md#24d) |
| [25D](README.md#25d) | [Conway & Sloane](#cs)<br>1982 | 197,056 | [**197,601**](README.md#25d) |
| [26D](README.md#26d) | [Conway & Sloane](#cs)<br>1982 | 198,550 | [**201,236**](README.md#26d) |
| [27D](README.md#27d) | [Conway & Sloane](#cs)<br>1982 | 200,044 | [**210,108**](README.md#27d) |
| [28D](README.md#28d) | [Conway & Sloane](#cs)<br>1982 | 204,520 | [**225,072**](README.md#28d) |
| [29D](README.md#29d) | [Conway & Sloane](#cs)<br>1982 | 209,496 | [**232,936**](README.md#29d) |
| [30D](README.md#30d) | [Conway & Sloane](#cs)<br>1982 | 220,440 | [**249,860**](README.md#30d) |
| [31D](README.md#31d) | [Conway & Sloane](#cs)<br>1982 | 238,350 | [**277,618**](README.md#31d) |
| [32D](README.md#32d) | [Barnes & Wall](#bw)<br>1959 | 346,432 | [**431,848**](README.md#32d) |
| [33D](README.md#33d) | [Conway & Sloane tables](#qext)<br>Documented 1999 | 362,048 | [**442,810**](README.md#33d) |
| [34D](README.md#34d) | [Conway & Sloane tables](#qext)<br>Documented 1999 | 381,124 | [**457,348**](README.md#34d) |
| [35D](README.md#35d) | [Conway & Sloane tables](#qext)<br>Documented 1999 | 409,548 | [**486,996**](README.md#35d) |
| [36D](README.md#36d) | [Leech & Sloane](#ls71)<br>1971 | 484,568 | [**547,416**](README.md#36d) |
| [37D](README.md#37d) | [Conway & Sloane tables](#qext)<br>Documented 1999 | 496,232 | [**601,356**](README.md#37d) |
| [38D](README.md#38d) | [Conway & Sloane tables](#qext)<br>Documented 1999 | 566,652 | [**775,548**](README.md#38d) |
| [39D](README.md#39d) | [Conway & Sloane tables](#qext)<br>Documented 1999 | 755,988 | [**1,016,212**](README.md#39d) |
| [40D](README.md#40d) | [Leech & Sloane](#ls71)<br>1971 | 1,092,000 | [**1,355,696**](README.md#40d) |
| [41D](README.md#41d) | [Cohn / Brouwer tables](#codes)<br>Documented 2026-08-26 | 1,324,472 | [**1,460,172**](README.md#41d) |
| [42D](README.md#42d) | [G. J. Flores’s table](#f42)<br>Documented 2010 | 1,792,386 | [**1,994,419**](README.md#42d) |
| [43D](README.md#43d) | [Cohn / Brouwer tables (via Sun & Wang v1)](#code43)<br>Documented 2026-07-22 | 2,545,056 | [**2,947,230**](README.md#43d) |
| [44D](README.md#44d) | [Gabriele Nebe (via ERS v1)](#mw)<br>Documented 1998 | 4,153,600 | [**4,940,980**](README.md#44d) |
| [45D](README.md#45d) | [Cohn / Brouwer tables](#codes)<br>Documented 2026-08-26 | 7,379,838 | [**7,672,846**](README.md#45d) |
| [46D](README.md#46d) | [Sun & Wang v3](#sw46)<br>2026-08-18 | 12,309,600 | [**13,387,797**](README.md#46d) |
| [47D](README.md#47d) | [Munemasa & Venkov](#mv47)<br>Documented 2006 | 23,766,960 | [**23,766,960**](README.md#47d) |
| [48D](README.md#48d) | [Leech & Sloane](#ls71)<br>1971 | 52,416,000 | [**52,416,000**](README.md#48d) |
| [49D](README.md#49d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,416,002 | [**52,432,507**](README.md#49d) |
| [50D](README.md#50d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,416,006 | [**52,465,521**](README.md#50d) |
| [51D](README.md#51d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,416,012 | [**52,515,036**](README.md#51d) |
| [52D](README.md#52d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,416,024 | [**52,613,990**](README.md#52d) |
| [53D](README.md#53d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,416,040 | [**52,745,772**](README.md#53d) |
| [54D](README.md#54d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,416,072 | [**53,009,145**](README.md#54d) |
| [55D](README.md#55d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,416,126 | [**53,452,369**](README.md#55d) |
| [56D](README.md#56d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,416,240 | [**54,383,079**](README.md#56d) |
| [57D](README.md#57d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,416,306 | [**54,919,358**](README.md#57d) |
| [58D](README.md#58d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,416,510 | [**56,562,233**](README.md#58d) |
| [59D](README.md#59d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,416,604 | [**58,603,942**](README.md#59d) |
| [60D](README.md#60d) | [Leech & Sloane](#ls71)<br>1971 | 52,416,841 | [**91,455,752**](README.md#60d) |
| [61D](README.md#61d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 52,417,154 | [**133,619,738**](README.md#61d) |
| [62D](README.md#62d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 67,108,864 | [**192,253,092**](README.md#62d) |
| [63D](README.md#63d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 134,217,728 | [**256,280,626**](README.md#63d) |
| [64D](README.md#64d) | [Barnes & Wall](#bw)<br>1959 | 331,737,984 | [**449,150,112**](README.md#64d) |
| [65D](README.md#65d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/a778f43186470a322cebc5687aab97f13973aedc) (2026-10-24) | 331,743,186 | [**456,326,306**](README.md#65d) |
| [66D](README.md#66d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/9858be443af4040db139e6cc0e61aa75cc40088a) (2026-10-24) | 331,754,020 | [**468,221,094**](README.md#66d) |
| [67D](README.md#67d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/9858be443af4040db139e6cc0e61aa75cc40088a) (2026-10-24) | 331,760,006 | [**487,660,716**](README.md#67d) |
| [68D](README.md#68d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 331,771,800 | [**523,992,248**](README.md#68d) |
| [69D](README.md#69d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 331,777,786 | [**780,388,888**](README.md#69d) |
| [70D](README.md#70d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 331,790,300 | [**1,361,151,808**](README.md#70d) |
| [71D](README.md#71d) | [K. S. Chua / G. Nebe](#chua)<br>2010-08-17 | 2,603,658,750 | [**2,623,656,288**](README.md#71d) |
| [72D](README.md#72d) | [Gabriele Nebe v1](#g72)<br>2010-08-17 | 6,218,175,600 | [**6,218,175,600**](README.md#72d) |
| [73D](README.md#73d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,175,602 | [**6,218,449,010**](README.md#73d) |
| [74D](README.md#74d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,175,606 | [**6,218,995,830**](README.md#74d) |
| [75D](README.md#75d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,175,612 | [**6,219,816,924**](README.md#75d) |
| [76D](README.md#76d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,175,624 | [**6,221,459,976**](README.md#76d) |
| [77D](README.md#77d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,175,640 | [**6,223,602,120**](README.md#77d) |
| [78D](README.md#78d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,175,672 | [**6,227,401,200**](README.md#78d) |
| [79D](README.md#79d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,175,726 | [**6,233,904,106**](README.md#79d) |
| [80D](README.md#80d) | [Bachoc & Nebe (via ERS v1)](#b80)<br>Documented 1998 | 6,218,175,840 | [**6,246,307,680**](README.md#80d) |
| [81D](README.md#81d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,175,906 | [**6,252,789,569**](README.md#81d) |
| [82D](README.md#82d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,176,110 | [**6,270,956,424**](README.md#82d) |
| [83D](README.md#83d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,176,204 | [**6,279,504,178**](README.md#83d) |
| [84D](README.md#84d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,176,441 | [**6,292,855,461**](README.md#84d) |
| [85D](README.md#85d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,176,754 | [**6,300,121,943**](README.md#85d) |
| [86D](README.md#86d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,177,532 | [**8,033,409,760**](README.md#86d) |
| [87D](README.md#87d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,178,164 | [**8,186,967,312**](README.md#87d) |
| [88D](README.md#88d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,179,920 | [**13,448,341,516**](README.md#88d) |
| [89D](README.md#89d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,181,330 | [**15,187,022,354**](README.md#89d) |
| [90D](README.md#90d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,183,254 | [**22,257,594,908**](README.md#90d) |
| [91D](README.md#91d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 6,218,187,548 | [**25,924,645,212**](README.md#91d) |
| [92D](README.md#92d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 8,589,934,592 | [**34,514,701,416**](README.md#92d) |
| [93D](README.md#93d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 17,179,869,184 | [**49,547,941,880**](README.md#93d) |
| [94D](README.md#94d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 34,359,738,368 | [**78,452,051,192**](README.md#94d) |
| [95D](README.md#95d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 68,719,476,736 | [**117,106,757,232**](README.md#95d) |
| [96D](README.md#96d) | *Derived only*<br>[Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/commit/75a4047263135c4b4a84b9dd58c4bbbbf03177bd) (2026-08-30) | 141,736,018,112 | [**209,315,424,288**](README.md#96d) |

## Elementary constructions

Use ±1 in one dimension and a regular hexagon in two. In three dimensions the twelve vectors with two nonzero coordinates ±1, normalized to unit length, work.

* **Cross-polytope.** The vectors ±eᵢ in d dimensions give **2d** points. Distinct vectors have dot product 0 or −1.
* **Aₙ.** In d + 1 coordinates the differences eᵢ − eⱼ for i ≠ j lie in the d-dimensional hyperplane with coordinate sum zero. There are **d(d+1)** of them.
* **Dₙ.** In d coordinates use all four sign choices on each pair of axes, giving **2d(d−1)** points. Both root constructions have squared norm two and dot product at most one between distinct vectors. Normalizing gives the required angle.

## Spherical caps

Take a maximal configuration. Caps of angular radius π/3 around the points cover the unit sphere, since any uncovered direction would permit another point. The sum of their areas is therefore at least the area of the sphere. With Iₖ(x) the integral of sinᵏ(t) from 0 to x and k = d − 2, the [covering argument](#cap) gives **τ(d) ≥ ⌈Iₖ(π) / Iₖ(π/3)⌉**.

The [arithmetic check](test_history.py) uses I₀(x) = x, I₁(x) = 1 − cos x and k Iₖ(x) = (k−1) Iₖ₋₂(x) − cos(x) sinᵏ⁻¹(x). It rounds the numerator down and the denominator up with rational bounds. For [96D](README.md#96d), for example, the result is 10,844,172. The 1953 label dates the argument.

## Direct sums

Place two unit-vector configurations in orthogonal subspaces. All cross inner products are zero, so **τ(a+b) ≥ τ(a) + τ(b)**. For example, [80D](README.md#80d) inherits 6,218,175,600 + 240 = 6,218,175,840 from Γ₇₂ and E₈. This also appears in the historical [Nebe–Sloane comparison](../common/published.py).

Starting in 1873, after processing each year with new evidence, the builder takes the largest available sum over all splits in ascending dimension order. The 2026 pass ends on 29 August. These are year-end reconstructions, so a reported improvement within a year can precede a stronger sum using that year’s inputs. Direct sums stop at the handoff to the separately scored race.

In 68–71D the 64D result alone extends by 24, 40, 72 and 126. The code and section comparisons below raise these starting values further. The original comparisons in the construction registry remain historical.

## Four-coordinate layers

Keep the [64D ERS](#ers) sign code of size 2²⁸ and the 30,828 supports of size 16 with 2,048 signs each. Extend them by zeros. Use all 16 sign patterns on each of Q four-element subsets of the d coordinates, with no shared triple. Include the 2d signed axes. After normalization, two different supports of size four have inner product at most 2/4, two sign patterns on one support differ in at least one position, and adjacent layers have a support-size ratio of four. This yields **2²⁸ + 30,828 × 2,048 + 16Q + 2d**.

| Dimension | Q from [Bao and Ji v1, Theorem 4.9](https://arxiv.org/pdf/1401.2022v1#page=13) | Result |
|--:|--:|--:|
| [65D](README.md#65d) | 10,741 | 331,743,186 |
| [66D](README.md#66d) | 11,418 | 331,754,020 |
| [67D](README.md#67d) | 11,792 | 331,760,006 |
| [68D](README.md#68d) | 12,529 | 331,771,800 |
| [69D](README.md#69d) | 12,903 | 331,777,786 |
| [70D](README.md#70d) | 13,685 | 331,790,300 |
| [71D](README.md#71d) | 14,075 | 331,796,542 |

The [65D](#sqs65) and [66–70D](#sqs) inputs predate the final theorem. In [71D](#sqs71) this method is overtaken by a [section of Γ₇₂](#chua). The 2001 coefficient by itself established no unconditional lower bound. We use 2010, when the required lattice became available. In [70D](README.md#70d) the calculation needs two normals. The 71D theta series does not give that count.

## Sign-code comparisons

Replace each binary word by signs scaled by 1/√d. Distance h gives inner product 1 − 2h/d, so h ≥ d/4 suffices. Fixing a majority bit and deleting that coordinate keeps at least half the words without reducing their distances. See [62–63D](#short), [90–96D](#z8) and the [96D comparison](#ers96).

## Source notes

The links below point to the evidence for each group of values. [Leaps in Bounds](https://github.com/daniel-munro/leaps-in-bounds/blob/main/literature/bounds/kissing-number.csv) helped trace the 1–24D literature. Further checks used [Cohn’s table](https://dspace.mit.edu/handle/1721.1/153312), [the lattice catalogue](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/neb72.html) and the [dated reviews](SOURCES.md).

### KEPLER

**[Johannes Kepler](https://readancienttexts.com/kepler/strena_seu_de_nive/1)** (1611)<br>Publication, Triangular layers and stacked spheres

[2D](README.md#2d) 6 &emsp; [3D](README.md#3d) 12

In Strena seu de nive sexangula Kepler explicitly counts six around one in a triangular layer, then twelve as 4 + 4 + 4 or 6 + 3 + 3. The date is an early written witness to arrangements already known.

### NEWTON

**[Newton and Gregory](https://mathworld.wolfram.com/KissingNumber.html)** (1694)<br>Historical account, Twelve neighbours in three dimensions

[3D](README.md#3d) 12

The discussion concerned a possible thirteenth sphere. Twelve were already known. The date marks the question, not the discovery of the arrangement.

### CELL

**[Ludwig Schläfli](https://doi.org/10.1112/mtk.12075)** (1852)<br>Construction, 24-cell

[4D](README.md#4d) 24

Schläfli’s manuscript on regular polytopes dates to around 1852. Publication followed in 1901. Its 24 vertices give the lower bound.

### CROSS

**[Schläfli’s regular polytopes](https://people.math.osu.edu/davis.12/davisbook.pdf#page=441)** (1852)<br>Derived, Cross-polytope with 2d vertices

[5D](README.md#5d) through [96D](README.md#96d) &emsp; [All counts](literature.csv)

The d-dimensional cross-polytope has the signed coordinate axes as vertices. [Coxeter’s historical account](https://mathshistory.st-andrews.ac.uk/Extras/Coxeter_prefaces/) dates completion of Schläfli’s manuscript to 1852. This gives a common starting construction for 5–96D. The date concerns the polytope family.

### KZ

**[Korkine & Zolotareff](https://doi.org/10.1007/BF01442795)** (1873)<br>Construction, D₅, E₆, E₇, E₈ and Λ₉

[5D](README.md#5d) 40 &emsp; [6D](README.md#6d) 72 &emsp; [7D](README.md#7d) 126 &emsp; [8D](README.md#8d) 240 &emsp; [9D](README.md#9d) 272

Sur les formes quadratiques. The date belongs to the lattices. See also Conway and Sloane (1995), pp. 383–385, and Leech (1964), Table I, for the counts.

### AN

**[Korkine & Zolotareff’s Uₙ](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/9CD474CA7EEA93A722E5BBAE23A0C4EE/S0008414X00031151a.pdf/div-class-title-extreme-forms-div.pdf#page=27)** (1873)<br>Derived, Aₙ roots, d(d+1) points

[10D](README.md#10d) through [96D](README.md#96d) &emsp; [All counts](literature.csv)

Coxeter, Extreme forms (1951), p. 417, identifies the form Uₙ on [p. 367 of the 1873 paper](https://doi.org/10.1007/BF01442795). The count follows from the [differences of coordinate vectors](#elementary-constructions).

### DN

**[Korkine & Zolotareff’s Vₙ](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/korkine.pdf)** (1877)<br>Derived, Dₙ roots, 2d(d−1) points

[10D](README.md#10d) through [96D](README.md#96d) &emsp; [All counts](literature.csv)

Sur les formes quadratiques positives (1877), used here as a checkpoint for the family. [Coxeter, p. 418](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/9CD474CA7EEA93A722E5BBAE23A0C4EE/S0008414X00031151a.pdf/div-class-title-extreme-forms-div.pdf#page=28) and [the identification of Vₙ with Dₙ](https://www.mathnet.ru/php/getFT.phtml?jrnid=rm&paperid=129&what=fullteng#page=2) give the change of notation. The [root count](#elementary-constructions) is a deduction. No priority claim is attached to 1877.

### CHAUNDY

**[T. W. Chaundy](https://neilsloane.com/doc/BEST/Me194.pdf#page=3)** (1946)<br>Construction, Λ₁₀

[10D](README.md#10d) 336

Conway and Sloane identify the lattice in their historical survey, citing Chaundy (1946), The arithmetic minima of positive quadratic forms. Leech (1964), Table I, gives the count.

### CT

**[Coxeter & Todd](https://doi.org/10.4153/CJM-1953-043-4)** (1953)<br>Construction, K₁₂ lattice

[12D](README.md#12d) 756

An extreme duodenary form. See Leech (1964), §2.1 and Table I, for the contact count.

### CAP

**[Chabauty’s covering argument (via Jenssen et al. v2)](https://arxiv.org/pdf/1803.02702v2#page=3)** (1953)<br>Derived, Reciprocal area of a spherical cap

[43D](README.md#43d) through [96D](README.md#96d) &emsp; [All counts](literature.csv)

[Jenssen, Joos and Perkins v2](https://arxiv.org/pdf/1803.02702v2#page=12) trace the covering argument to Chabauty (1953), Shannon (1959) and Wyner (1965). We evaluate the finite [cap bound](#spherical-caps) in the dimensions where it improves on Dₙ. These integers are retrospective evaluations. No asymptotic error term is used.

### BARNES

**[E. S. Barnes](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/KAPPA11.html)** (1959)<br>Construction, K₁₁ lattice

[11D](README.md#11d) 432

K₁₁ has 432 shortest vectors. Conway and Sloane’s [historical survey](https://neilsloane.com/doc/BEST/Me194.pdf#page=3) attributes the dense lattice to Barnes (1959). The [Λ₁₁ lattice](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/LAMBDA11.html) has a different count.

### BW

**[Barnes & Wall](https://doi.org/10.1017/S1446788700025064)** (1959)<br>Construction, Barnes–Wall minimal shells

[16D](README.md#16d) 4,320 &emsp; [32D](README.md#32d) 146,880 &emsp; [64D](README.md#64d) 9,694,080

The original lattice family. See Leech (1964), Table II, and Edel–Rains–Sloane (1998), introduction, for these shell sizes. BW₆₄ precedes the stronger 48D direct sums.

### L64

**[John Leech](https://doi.org/10.4153/CJM-1964-065-1)** (1964)<br>Publication, Sections of the 98,256-point construction

[12D](README.md#12d) 648 &emsp; [13D](README.md#13d) 906 &emsp; [14D](README.md#14d) 1,422 &emsp; [15D](README.md#15d) 2,340 &emsp; [17D](README.md#17d) 5,346 &emsp; [18D](README.md#18d) 7,398 &emsp; [19D](README.md#19d) 10,668 &emsp; [20D](README.md#20d) 17,400 &emsp; [21D](README.md#21d) 27,720 &emsp; [22D](README.md#22d) 43,164 &emsp; [23D](README.md#23d) 65,780 &emsp; [24D](README.md#24d) 98,256

Some sphere packings in higher space, §2.4 and Table II, p. 674. These are the earlier 24D packing and its sections. The 17–21D values already occur here, before the 1967 paper. The 12D section lies below the Coxeter–Todd lattice.

### LATTICE11

**[John Leech](https://doi.org/10.4153/CJM-1964-065-1)** (1964)<br>Dated source, Lattice section with 438 contacts

[11D](README.md#11d) 438

The lattice comparison on p. 673 immediately precedes the 440-point nonlattice section. The 438-point lattice differs from the denser K₁₁ lattice with 432 contacts.

### L11

**[John Leech](https://doi.org/10.4153/CJM-1964-065-1)** (1964)<br>Publication, Section of a nonlattice packing

[11D](README.md#11d) 440

Some sphere packings in higher space, pp. 673–674 and Table I. This section gains two contacts over the lattice section.

### TAB64

**[John Leech](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/78481FE55E4657C2B108C211CB8EFD10/S0008414X00035744a.pdf/div-class-title-some-sphere-packings-in-higher-space-div.pdf#page=18)** (1964)<br>Dated source, Printed table of lower-dimensional counts

[1D](README.md#1d) 2 &emsp; [2D](README.md#2d) 6 &emsp; [3D](README.md#3d) 12 &emsp; [4D](README.md#4d) 24 &emsp; [5D](README.md#5d) 40 &emsp; [6D](README.md#6d) 72 &emsp; [7D](README.md#7d) 126 &emsp; [8D](README.md#8d) 240 &emsp; [9D](README.md#9d) 272 &emsp; [10D](README.md#10d) 336 &emsp; [12D](README.md#12d) 756 &emsp; [16D](README.md#16d) 4,320

Tables I and II, p. 674, give a numerical check on these earlier constructions. This is a dated table for the elementary 1D count. We assign no discovery date to the two endpoints of a line.

### L67

**[John Leech](https://doi.org/10.4153/CJM-1967-017-0)** (1967)<br>Publication, Leech lattice and sections

[22D](README.md#22d) 49,896 &emsp; [23D](README.md#23d) 93,150 &emsp; [24D](README.md#24d) 196,560

Notes on sphere packings, Table I. The paper was received in 1965. The 1979 proofs of optimality in dimension 24 concern the upper bound.

### K13

**[Leech & Sloane](https://neilsloane.com/doc/Me7.pdf#page=4)** (1970-09)<br>Dated source, K₁₃ branch section

[13D](README.md#13d) 918

Table 1 includes both Λ₁₃ with 906 contacts and the K₁₃ lattice with 918. The latter is a branch section described in §2. Leech’s 1967 comparison still lists 906.

### LS70A

**[Leech & Sloane](https://neilsloane.com/doc/Me7.pdf#page=3)** (1970-09)<br>Publication, Code packings P₁₀a, P₁₁a and the Steiner arrangement P₁₄a

[10D](README.md#10d) 372 &emsp; [11D](README.md#11d) 566 &emsp; [14D](README.md#14d) 1,484

Table 1 and §§1–3. The first column of contact numbers records the maximum at a single sphere. P₁₄a uses 91 blocks of a Steiner quadruple system. The next steps in these dimensions are in the same paper.

### LS70

**[Leech & Sloane](https://neilsloane.com/doc/Me7.pdf)** (1970-09)<br>Publication, Packings and local arrangements from codes

[9D](README.md#9d) 306 &emsp; [10D](README.md#10d) 500 &emsp; [11D](README.md#11d) 576 &emsp; [12D](README.md#12d) 840 &emsp; [13D](README.md#13d) 1,130 &emsp; [14D](README.md#14d) 1,582 &emsp; [15D](README.md#15d) 2,564

New sphere packings in dimensions 9–15, Table 1. These include the stronger alternatives P₁₀b, P₁₁b and P₁₄b. This announcement predates the 1971 paper. Local arrangements suffice for kissing numbers.

### LS13SEC

**[Leech & Sloane](https://neilsloane.com/doc/Me7.pdf#page=2)** (1970-09)<br>Publication, 13D section of P₁₄a

[13D](README.md#13d) 1,066

Section 3 uses this section to build P₁₄b with 1,582 contacts. The earlier P₁₃a in the same paper already has 1,130.

### LS71

**[Leech & Sloane](https://neilsloane.com/doc/Me14.pdf#page=26)** (1971)<br>Publication, Lattices from codes, including P₄₈

[32D](README.md#32d) 208,320 &emsp; [36D](README.md#36d) 234,456 &emsp; [40D](README.md#40d) 531,120 &emsp; [48D](README.md#48d) 52,416,000 &emsp; [60D](README.md#60d) 3,908,160

Sphere packings and error-correcting codes, Table II, p. 743. Its 60D lattice has 3,908,160 contacts. The P₄₈ shell already gives a stronger bound in all dimensions from 48 up.

### OS

**[Odlyzko & Sloane](https://doi.org/10.1016/0097-3165(79)90074-8)** (1979)<br>Publication, Eleven-dimensional configuration

[11D](README.md#11d) 582

New bounds on the number of unit spheres that can touch a unit sphere in n dimensions, Table I. The same paper also discusses upper bounds.

### CS

**[Conway & Sloane](https://doi.org/10.2307/2007025)** (1982)<br>Construction, Laminated lattices Λ₂₅ to Λ₃₁

[25D](README.md#25d) 196,656 &emsp; [26D](README.md#26d) 196,848 &emsp; [27D](README.md#27d) 197,142 &emsp; [28D](README.md#28d) 197,736 &emsp; [29D](README.md#29d) 198,506 &emsp; [30D](README.md#30d) 200,046 &emsp; [31D](README.md#31d) 202,692

Laminated lattices, [p. 617](https://neilsloane.com/doc/Me95.pdf#page=25), gives the maximum for Λ₂₅ as 196,560 + 96. We date the family to 1982. For the individual counts use the corrected list in [Cohn et al. (2011), §7 and Table 3 v1](https://arxiv.org/pdf/1102.5060v1#page=18), which also cites [Musès (1997)](https://doi.org/10.1016/S0096-3003%2897%2900004-0). The construction date alone does not establish when every count first appeared.

### Q32

**[H.-G. Quebbemann](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/Q32.html)** (1987)<br>Construction, Q₃₂ lattice

[32D](README.md#32d) 261,120

Quebbemann’s lattice is dated here by the 1987 publication Lattices with theta-functions for G(√2) and linear codes. [Edel–Rains–Sloane v1](https://arxiv.org/pdf/math/0207291v1#page=2) give the count.

### EZ

**[Ericson & Zinoviev](https://www.mathnet.ru/eng/ppi1345)** (1992)<br>Publication, Spherical packings from codes

[40D](README.md#40d) 858,800 &emsp; [64D](README.md#64d) 273,935,235

New packings on a finite-dimensional Euclidean sphere. Edel–Rains–Sloane explicitly acknowledge the two prior bounds in their postscript.

### SMITH

**[Warren D. Smith (via ERS v1)](https://arxiv.org/pdf/math/0207291v1#page=4)** (1997-05)<br>Report, Even sign changes on 2,754 words

[36D](README.md#36d) 352,512

Personal communication dated May 1997 by Edel–Rains–Sloane, §3. They record the order of this and the Hardin–Sloane improvement.

### HS

**[Hardin & Sloane (via ERS v1)](https://arxiv.org/pdf/math/0207291v1#page=4)** (1998)<br>Dated source, Additional fractional coordinates

[36D](README.md#36d) 386,570

Earlier result reported in Edel–Rains–Sloane, §3. No separate day of discovery is given.

### MW

**[Gabriele Nebe (via ERS v1)](https://arxiv.org/pdf/math/0207291v1#page=2)** (1998)<br>Dated source, Mordell–Weil lattice MW₄₄

[44D](README.md#44d) 2,708,112

The introduction cites Nebe, Some cyclo-quaternionic lattices (1998), for this count.

### B80

**[Bachoc & Nebe (via ERS v1)](https://arxiv.org/pdf/math/0207291v1#page=2)** (1998)<br>Dated source, 80-dimensional lattice

[80D](README.md#80d) 1,250,172,000

The introduction cites Bachoc and Nebe, Extremal lattices of minimum 8 related to the Mathieu group M₂₂ (1998).

### ERS

**[Edel, Rains & Sloane v1](https://arxiv.org/pdf/math/0207291v1#page=3)** (1998)<br>Publication, Nested supports and sign codes

[32D](README.md#32d) 276,032 &emsp; [36D](README.md#36d) 438,872 &emsp; [40D](README.md#40d) 991,792 &emsp; [44D](README.md#44d) 2,948,552 &emsp; [64D](README.md#64d) 331,737,984 &emsp; [80D](README.md#80d) 1,368,532,064

On kissing numbers in dimensions 32 to 128, §3, published in 1998 and uploaded to arXiv in 2002. These are the six worked improvements within 1–96D. The article does not tabulate the intervening dimensions.

### SHORT

**[Shortened sign layer (via ERS v1)](https://arxiv.org/pdf/math/0207291v1#page=4)** (1998)<br>Derived, Shorten the 64-bit distance-16 code

[62D](README.md#62d) 67,108,864 &emsp; [63D](README.md#63d) 134,217,728

The 64D example uses a binary code of size 2²⁸. Fix one or two coordinates by majority, then delete them. The resulting sign vectors retain distance at least 16. The year dates the input.

### N64

**[Gabriele Nebe (via ERS v1)](https://arxiv.org/pdf/math/0207291v1#page=2)** (1998)<br>Dated source, Extremal 3-modular lattice

[64D](README.md#64d) 138,458,880

Edel, Rains and Sloane cite Nebe’s lattice and preprint in their introduction. Their postscript acknowledges the stronger nonlattice bound of Ericson and Zinoviev from 1992.

### SQS

**[ERS with quadruple packings (via Bao & Ji v1)](https://arxiv.org/pdf/1401.2022v1#page=2)** (1998)<br>Derived, Larger four-coordinate layers

[66D](README.md#66d) 331,754,020 &emsp; [67D](README.md#67d) 331,760,006 &emsp; [68D](README.md#68d) 331,771,800 &emsp; [69D](README.md#69d) 331,777,786 &emsp; [70D](README.md#70d) 331,790,300

Theorem 1.1 and its introduction trace these cases to [Hanani (1960)](https://doi.org/10.4153/CJM-1960-013-3) and Brouwer (1978). The last required input was the 64D support family in [ERS (1998)](#ers). See [layer sizes](#four-coordinate-layers) for the calculation. The 1998 paper did not tabulate these dimensions.

### QEXT

**[Conway & Sloane tables](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1130-01.pdf#page=6)** (1999)<br>Dated source, Extensions of Q₃₂

[33D](README.md#33d) 262,272 &emsp; [34D](README.md#34d) 264,576 &emsp; [35D](README.md#35d) 268,032 &emsp; [36D](README.md#36d) 274,944 &emsp; [37D](README.md#37d) 284,160 &emsp; [38D](README.md#38d) 302,592 &emsp; [39D](README.md#39d) 333,696 &emsp; [40D](README.md#40d) 399,360

Sphere Packings, Lattices and Groups, 3rd ed., Table I.2(b), reprinted by Hitotumatu. The date is a table checkpoint. See also the lattice column in Flores, pp. 37–38.

### CS99

**[Conway & Sloane tables](https://dialnet.unirioja.es/descarga/articulo/8832465.pdf#page=20)** (1999)<br>Dated source, Further evaluations of the ERS method

[33D](README.md#33d) 294,592 &emsp; [34D](README.md#34d) 318,020 &emsp; [35D](README.md#35d) 370,892 &emsp; [37D](README.md#37d) 439,016 &emsp; [38D](README.md#38d) 566,652 &emsp; [39D](README.md#39d) 714,184

See [Table I.2(b)](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1130-01.pdf#page=6) of Sphere Packings, Lattices and Groups and the historical compilation by G. J. Flores (2010), final table. We use the legible counts in Flores. The ERS paper refers readers to a separate table for additional dimensions.

### ZE

**[Zinoviev & Ericson](https://www.mathnet.ru/eng/ppi457)** (1999)<br>Publication, Contact configurations from codes

[13D](README.md#13d) 1,154 &emsp; [14D](README.md#14d) 1,606

New lower bounds for contact numbers in small dimensions, Theorems 1 and 2.

### Z8

**[Duursma, Greferath, Litsyn & Schmidt](https://doi.org/10.1109/18.923742)** (2001)<br>Derived, Nonlinear Golay lift and shortenings

[90D](README.md#90d) 2,147,483,648 &emsp; [91D](README.md#91d) 4,294,967,296 &emsp; [92D](README.md#92d) 8,589,934,592 &emsp; [93D](README.md#93d) 17,179,869,184 &emsp; [94D](README.md#94d) 34,359,738,368 &emsp; [95D](README.md#95d) 68,719,476,736 &emsp; [96D](README.md#96d) 137,438,953,472

A Z8-linear lift of the binary Golay code and a nonlinear binary (96, 2³⁷, 24)-code. The dates concern the code. These kissing bounds follow from the sign map and up to six shortenings. In 90D and 91D the resulting comparisons were overtaken by Γ₇₂ in 2010.

### SQS65

**[ERS with Ji’s quadruple packing (via Bao & Ji v1)](https://arxiv.org/pdf/1401.2022v1#page=2)** (2006)<br>Derived, 10,741 four-coordinate supports

[65D](README.md#65d) 331,743,186

Theorem 1.1 includes 65 and credits the 6k + 5 case, apart from a list of exceptions, to L. Ji (2006). See the [layer sizes](#four-coordinate-layers) and [repository check](../verifications/improved/dim65-optimal-quadruple-layer/).

### MV47

**[Munemasa & Venkov](https://www.math.is.tohoku.ac.jp/~munemasa/documents/2006-04-01-Manila.pdf#page=60)** (2006)<br>Dated source, Orthogonal subset of a 48D minimal shell

[47D](README.md#47d) 23,766,960

In slides 60–62 Munemasa gives the subconstituent sizes for a norm-six vector. The central value counts minimal vectors perpendicular to it. They lie in 47 dimensions. [Boyvalenkov and Cherkashin](#bc) later explicitly discuss that interpretation.

### F42

**[G. J. Flores’s table](https://dialnet.unirioja.es/descarga/articulo/8832465.pdf#page=20)** (2010)<br>Dated source, ERS code bound

[42D](README.md#42d) 1,196,788

El problema de las 13 esferas, Parte II, final table. Flores attributes this to ERS. The 1998 article gives no separate 42D figure. For 80D we use the primary ERS example, which disagrees with the entry in Flores.

### G72

**[Gabriele Nebe v1](https://arxiv.org/abs/1008.2862v1)** (2010-08-17)<br>Construction, Minimal vectors of Γ₇₂

[72D](README.md#72d) 6,218,175,600

An even unimodular 72-dimensional lattice of minimum 8. First preprint in 2010 and journal article in 2012. The lattice catalogue lists 6,218,175,600 minimal vectors.

### CHUA

**[K. S. Chua / G. Nebe](https://oeis.org/A064163)** (2010-08-17)<br>Construction, 71D section perpendicular to a minimal vector of Γ₇₂

[71D](README.md#71d) 2,603,658,750

On 19 September 2001 Kok Seng Chua recorded the theta series of this section **conditional on existence**. Its first positive-norm coefficient is 2,603,658,750. [Nebe’s 2010 construction](#g72) supplied the missing lattice. The section has minimum 8, so its shortest vectors give the kissing bound. The [August 2026 calculation](../verifications/improved/dim70-71-gamma72-cross-sections/) independently recovers the count and scores zero. The two sources establish separate facts.

### CJKT288

**[Cohn, Jiao, Kumar & Torquato v1](https://arxiv.org/pdf/1102.5060v1#page=24)** (2011-02-24)<br>Publication, Disjoint Leech subsets of size 288

[25D](README.md#25d) 196,848 &emsp; [26D](README.md#26d) 197,712 &emsp; [27D](README.md#27d) 198,576 &emsp; [28D](README.md#28d) 201,156 &emsp; [29D](README.md#29d) 203,430 &emsp; [30D](README.md#30d) 210,200 &emsp; [31D](README.md#31d) 217,588

Rigidity of spherical codes, Table 4. The two columns demonstrate what the same method achieves with two sizes of starting subset. Both appeared in one preprint.

### CJKT

**[Cohn, Jiao, Kumar & Torquato v1](https://arxiv.org/pdf/1102.5060v1#page=24)** (2011-02-24)<br>Publication, Disjoint Leech subsets of size 480

[25D](README.md#25d) 197,040 &emsp; [26D](README.md#26d) 198,480 &emsp; [27D](README.md#27d) 199,912 &emsp; [28D](README.md#28d) 204,188 &emsp; [29D](README.md#29d) 207,930 &emsp; [30D](README.md#30d) 219,008 &emsp; [31D](README.md#31d) 230,872 &emsp; [32D](README.md#32d) 266,544

Tables 1 and 4. Using 480 points instead of 288 raises all seven counts. In 32D the authors also report 266,544, already below the 1998 ERS bound.

### SQS71

**[ERS with Bao and Ji’s quadruple packing (via Bao & Ji v1)](https://arxiv.org/pdf/1401.2022v1#page=6)** (2014-01-09)<br>Derived, 14,075 four-coordinate supports

[71D](README.md#71d) 331,796,542

The direct 71-point design in §2 supplies the remaining [four-coordinate layer](#four-coordinate-layers). This comparison already falls below the Γ₇₂ section.

### OZ46

**[Ozeki’s theta coefficients](https://doi.org/10.21099/tkbjm/1492104601)** (2016)<br>Derived, Perpendicular to two minimal vectors in P₄₈

[46D](README.md#46d) 12,309,600

Tables of degree-two and degree-three coefficients determine the average section size. Dividing 23,775,066,324,172,800,000 by 1,931,424,768,000 gives 12,309,600, so some section has at least this size. See [the calculation in §7](../common/PROOF-kpoint.md) and [Sun and Wang’s explicit count](#sw46).

### KKW480

**[Kallal, Kan & Wang v1](https://arxiv.org/pdf/1608.07270v1#page=12)** (2016-08-25)<br>Publication, Improved estimates with 480-point subsets

[28D](README.md#28d) 204,188 &emsp; [29D](README.md#29d) 207,930 &emsp; [30D](README.md#30d) 219,012 &emsp; [31D](README.md#31d) 230,880

Table 5 applies Algorithms 4.14 and 4.15 to the earlier subset size. This already improves 30D by four and 31D by eight.

### KKWPROP

**[Kallal, Kan & Wang v1](https://arxiv.org/pdf/1608.07270v1#page=5)** (2016-08-25)<br>Publication, 488-point subsets with Proposition 1.3

[25D](README.md#25d) 197,048 &emsp; [26D](README.md#26d) 198,512 &emsp; [27D](README.md#27d) 199,968 &emsp; [28D](README.md#28d) 204,312 &emsp; [29D](README.md#29d) 208,114 &emsp; [30D](README.md#30d) 219,368 &emsp; [31D](README.md#31d) 231,412

Table 4, Proposition 1.3 column. The steps in this release are ordered by strength within each dimension. They compare methods, with no inference about the order of discovery.

### KKWREC

**[Kallal, Kan & Wang v1](https://arxiv.org/pdf/1608.07270v1#page=12)** (2016-08-25)<br>Publication, Refined estimates with 488-point subsets

[28D](README.md#28d) 204,316 &emsp; [29D](README.md#29d) 208,120 &emsp; [30D](README.md#30d) 219,380 &emsp; [31D](README.md#31d) 231,428

Table 5, second column. The recursive estimates improve the basic 488-point calculation and remain below the explicit sets in Table 4.

### KKW

**[Kallal, Kan & Wang v1](https://arxiv.org/pdf/1608.07270v1#page=2)** (2016-08-25)<br>Publication, Explicit disjoint sets with a 488-point starting subset

[25D](README.md#25d) 197,048 &emsp; [26D](README.md#26d) 198,512 &emsp; [27D](README.md#27d) 199,976 &emsp; [28D](README.md#28d) 204,368 &emsp; [29D](README.md#29d) 208,272 &emsp; [30D](README.md#30d) 219,984 &emsp; [31D](README.md#31d) 232,874

Improved lower bounds for kissing numbers in dimensions 25 through 31, Tables 2 and 4. The explicit configurations match Proposition 1.3 in 25D and 26D. First preprint in 2016, journal article in 2017.

### BROUWER

**[Brouwer’s table](https://aeb.win.tue.nl/codes/Andw.html-old2#kiss)** (2018-03-31)<br>Dated source, ERS layers with updated binary codes

[32D](README.md#32d) 345,408 &emsp; [33D](README.md#33d) 360,640 &emsp; [34D](README.md#34d) 380,868 &emsp; [35D](README.md#35d) 409,548 &emsp; [36D](README.md#36d) 484,568 &emsp; [37D](README.md#37d) 494,312 &emsp; [38D](README.md#38d) 566,652 &emsp; [39D](README.md#39d) 755,988 &emsp; [40D](README.md#40d) 1,064,368

The archived A(n,8,8) page explicitly lists all nine kissing bounds. The date comes from its HTTP Last-Modified header (UTC). The same numbers survive in the [March 2026 copy](https://aeb.win.tue.nl/codes/Andw.html-old4#kiss). The 38D value is unchanged from the earlier table.

### GANZ

**[Ganzhinov v1](https://arxiv.org/abs/2207.08266v1)** (2022-07-17)<br>Publication, Few-distance spherical configurations

[10D](README.md#10d) 510 &emsp; [11D](README.md#11d) 592 &emsp; [14D](README.md#14d) 1,932

See the three applications to kissing numbers. First preprint in 2022 and Linear Algebra and its Applications article in 2025.

### BC

**[Boyvalenkov & Cherkashin v1](https://arxiv.org/pdf/2312.05121v1#page=5)** (2023-12-08)<br>Publication, Zero inner products with a fixed minimal vector of P₄₈

[47D](README.md#47d) 23,766,960

Equation (3) and the following paragraph give the 47D interpretation. This precedes the later full sweep and the correction of the smaller table entry.

### CL

**[Cohn & Li v1](https://arxiv.org/pdf/2411.04916v1)** (2024-11-07)<br>Publication, Odd signs and Barnes–Wall layers

[17D](README.md#17d) 5,730 &emsp; [18D](README.md#18d) 7,654 &emsp; [19D](README.md#19d) 11,692 &emsp; [20D](README.md#20d) 19,448 &emsp; [21D](README.md#21d) 29,768

Improved kissing numbers in seventeen through twenty-one dimensions, Table 1. The preceding 17–21D counts also appear in Leech’s 1964 table.

### AE

**[Novikov et al., AlphaEvolve v1](https://arxiv.org/abs/2506.13131v1)** (2025-06-16)<br>Publication, Searched configuration

[11D](README.md#11d) 593

AlphaEvolve, Appendix B.11. See also the recap in the EinsteinArena paper.

### PS1

**[Ma et al., PackingStar v1](https://arxiv.org/pdf/2511.13391v1#page=6)** (2025-11-17)<br>Publication, Leech subsets, first release

[25D](README.md#25d) 197,056 &emsp; [26D](README.md#26d) 198,550 &emsp; [27D](README.md#27d) 200,044 &emsp; [28D](README.md#28d) 204,520 &emsp; [29D](README.md#29d) 209,496 &emsp; [30D](README.md#30d) 220,440 &emsp; [31D](README.md#31d) 238,078

Table 2 of the first release. Its note predicts 238,350 in 31D but reports only 238,078.

### PS2

**[Ma et al., PackingStar v2](https://arxiv.org/pdf/2511.13391v2#page=7)** (2026-01-21)<br>Publication, Revised 31D construction

[31D](README.md#31d) 238,350

The second version supplies the larger 31D count, 272 above the first release.

### HO

**[B. S. Ho v1](https://arxiv.org/abs/2603.10425v1)** (2026-03-11)<br>Publication, Odd-sign construction

[19D](README.md#19d) 11,948

A new lower bound for the kissing number in 19 dimensions. The increase over Cohn and Li is 256.

### EA1

**[EinsteinArena](https://federicobianchi.io/research/2026/04/12/kissing-number/)** (2026-04)<br>Report, First valid improvement

[11D](README.md#11d) 594

Bianchi’s account of the April work distinguishes an unsuccessful April 8 submission from the valid configuration found later.

### EA2

**[Bianchi et al., EinsteinArena v1](https://arxiv.org/pdf/2606.10402v1#page=7)** (2026-06-09)<br>Dated source, Integer coordinates

[11D](README.md#11d) 600

The June paper describes intermediate solutions through 600 and the shared set of 496 vectors. Use the paper date as an upper limit, not a discovery date.

### EA3

**[Bianchi et al., EinsteinArena v1](https://arxiv.org/pdf/2606.10402v1#page=7)** (2026-06-09)<br>Dated source, Coordinates in ℤ[√2]

[11D](README.md#11d) 604

The report describes 604 after 600 and gives the construction in Appendix B. The authors date the results to the spring.

### T12

**[Takhanov, Assylbekov & Yun v1](https://arxiv.org/abs/2606.18984v1)** (2026-06-17)<br>Publication, Numerical Riesz energy optimization

[12D](README.md#12d) 841

A place for the 841st sphere. This is the numerical construction reported by the authors and accepted in Cohn’s comparison table.

### CODE43

**[Cohn / Brouwer tables (via Sun & Wang v1)](https://arxiv.org/html/2607.20359v1)** (2026-07-22)<br>Dated source, ERS code bound

[43D](README.md#43d) 1,745,692

Sun and Wang explicitly state the comparison in §1 and §3 of their original preprint. The date gives an upper limit for the appearance of the older value.

### SW

**[Sun & Wang v1](https://arxiv.org/html/2607.20359v1)** (2026-07-22)<br>Publication, Antipode construction

[43D](README.md#43d) 2,060,399

The original preprint reports this gain over 1,745,692. It disappears from a comparison of the last version alone.

### ECH

**[William Echols v1](https://arxiv.org/pdf/2608.13906v1#page=4)** (2026-08-14)<br>Publication, Improved weight-eight support codes

[32D](README.md#32d) 346,432 &emsp; [33D](README.md#33d) 362,048 &emsp; [34D](README.md#34d) 381,124 &emsp; [37D](README.md#37d) 496,232

New lower bounds for constant-weight codes via seeded bit-swap tabu search, Table 2.

### SW46

**[Sun & Wang v3](https://arxiv.org/abs/2607.20359v3)** (2026-08-18)<br>Publication, Count of a 1982 cross-section

[46D](README.md#46d) 12,309,600

Table 3 of v3. Ozeki’s 2016 theta coefficients imply this count as a quotient. The project reproduces the calculation in common/PROOF-kpoint.md, §7.

### CODES

**[Cohn / Brouwer tables](../common/published.py)** (2026-08-26)<br>Dated source, Earlier code-based comparisons

[41D](README.md#41d) 1,170,384 &emsp; [42D](README.md#42d) 1,250,676 &emsp; [45D](README.md#45d) 3,047,160 &emsp; [46D](README.md#46d) 5,318,060 &emsp; [47D](README.md#47d) 9,741,412

The repository checked the complete Cohn table on 26 August. See also [Table 5 of Dorofeev, Sun and Wang v4](https://arxiv.org/html/2607.20359v4#S5). The 46D and 47D entries were already below the bounds from P₄₈.

### DSWOLD

**[Dorofeev, Sun & Wang v4](https://arxiv.org/html/2607.20359v4#S5)** (2026-08-29)<br>Dated source, Counts of 1982 Conway–Sloane sections

[42D](README.md#42d) 1,541,292 &emsp; [43D](README.md#43d) 2,545,056 &emsp; [44D](README.md#44d) 4,153,600 &emsp; [45D](README.md#45d) 6,702,080

Section 5.1, Table 5. The 1982 paper provided the cross-sections. The listed figures date from their later enumeration. For 45D use the better of the two sections.

### DSW

**[Dorofeev, Sun & Wang v4](https://arxiv.org/html/2607.20359v4)** (2026-08-29)<br>Publication, New sections and a 45D antipode packing

[40D](README.md#40d) 1,092,000 &emsp; [41D](README.md#41d) 1,324,472 &emsp; [42D](README.md#42d) 1,792,386 &emsp; [45D](README.md#45d) 7,379,838

Version 4, Table 2 and §5. For 42D and 45D the gains follow the retrospective counts of the old sections.

### ERS96

**[Edel–Rains–Sloane (1998) + Golay lift (2001)](../common/source_review_20261028_z8.json)** (2026-08-29)<br>Retrospective comparison, Evaluated 28 Oct 2026

[96D](README.md#96d) 141,736,018,112

29 August is the scoring cutoff. On 28 October this project substituted the [2001 nonlinear code](#z8) into the [Edel–Rains–Sloane construction](#ers). The [four layers](../verifications/improved/dim88-96-z8-golay/#attribution-and-comparison-scope) give 137,438,953,472 + 4,294,967,296 + 2,097,152 + 192. The October result added 426,344,448 points above this derived bound.

[Dimension index](#dimension-index) &emsp; [Update instructions](SOURCES.md#updating-the-history)
