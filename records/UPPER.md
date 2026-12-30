# Kissing number upper bounds in dimensions 1–96

Through 30 December 2026 &emsp; [By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Methods and sources](UPPER_SOURCES.md) &emsp; [All decreases](upper-chronology.csv) &emsp; [Current intervals](upper-summary.csv) &emsp; [Lower bounds](CHRONOLOGY.md)

An upper bound U rules out every configuration of U + 1 spheres. Each table follows the **smallest integer upper bound** in the sources reviewed here. Only a decrease of at least one sphere enters the history. Each starting value is given separately.

Before the race, the chains contain **153** decreases from papers and tables, **255** evaluations of historical formulas and **47** retrospective LP comparisons. The formula dates refer to the methods. Only race results enter the contributor totals.

[![Kissing number intervals and the largest percentage reductions in 1–96D](upper-bounds.svg)](upper-bounds.svg)

## Spheres excluded

From 30 August 2026 through 30 December 2026 the race includes **440 decreases** in **90 dimensions**. A change from U to V earns U − V. A later proof of the same integer earns nothing. In [9D](#9d), Kremer took 363 to 361, and this project took 361 to 360.

The opening comparisons use the [August table](UPPER_SOURCES.md#opening-comparisons) through 48D and a **retrospective** two-point linear programming (LP) calculation in 49–96D. The latter was certified in December. The totals depend on these comparisons and the order of the reports found. Worldwide priority is uncertain.

| Contributor or team | Dimensions | Decreases | Excluded in 1–48D | Excluded in 49–96D | Total |
|:--|--:|--:|--:|--:|--:|
| This project | 87 | 343 | 21,431,567 | 79,853,078,897,232 | **79,853,100,328,799** |
| Chance Kremer | 41 | 75 | 75,961,817 | 0 | **75,961,817** |
| Qiyuan Gu | 6 | 6 | 387,672 | 0 | **387,672** |
| Cai, Jiang, Luo & Yu | 5 | 7 | 27 | 0 | **27** |
| K. Hashimoto | 3 | 3 | 6 | 0 | **6** |
| T. S. Tomar | 3 | 3 | 4 | 0 | **4** |
| U. Nyam-Osor | 3 | 3 | 3 | 0 | **3** |
| **All contributors** | **90** | **440** | **97,781,096** | **79,853,078,897,232** | **79,853,176,678,328** |

## Largest percentage reductions

Ranked by the decrease divided by the opening upper bound in each dimension.

| Dimension | Opening | Current | Excluded | Reduction |
|--:|--:|--:|--:|--:|
| [48](#48d) | 867,897,072 | 834,569,616 | 33,327,456 | **3.84002%** |
| [47](#47d) | 621,658,419 | 598,416,563 | 23,241,856 | **3.73869%** |
| [45](#45d) | 316,735,249 | 304,893,999 | 11,841,250 | **3.73853%** |
| [44](#44d) | 220,788,272 | 212,696,746 | 8,091,526 | **3.66484%** |
| [89](#89d) | 622,923,974,705,339 | 601,597,407,418,662 | 21,326,567,286,677 | **3.42362%** |
| [7](#7d) | 134 | 130 | 4 | **2.98507%** |
| [46](#46d) | 441,900,184 | 428,863,104 | 13,037,080 | **2.95023%** |
| [90](#90d) | 850,500,547,811,701 | 826,133,989,954,386 | 24,366,557,857,315 | **2.86497%** |
| [15](#15d) | 4,853 | 4,714 | 139 | **2.86421%** |
| [78](#78d) | 18,391,454,457,794 | 17,880,787,883,210 | 510,666,574,584 | **2.77665%** |

## By dimension

Choose a dimension for the full chain. The gap is the current upper bound minus the [current lower bound](README.md#by-dimension). The six solved dimensions have zero gap.

| Dimension | Lower | Upper | Gap | Race opening | Excluded | Reduction |
|--:|--:|--:|--:|--:|--:|--:|
| [1](#1d) | [2](README.md#1d) | **2** | 0 | 2 | — | — |
| [2](#2d) | [6](README.md#2d) | **6** | 0 | 6 | — | — |
| [3](#3d) | [12](README.md#3d) | **12** | 0 | 12 | — | — |
| [4](#4d) | [24](README.md#4d) | **24** | 0 | 24 | — | — |
| [5](#5d) | [40](README.md#5d) | **43** | 3 | 44 | 1 | 2.27273% |
| [6](#6d) | [72](README.md#6d) | **75** | 3 | 77 | 2 | 2.59740% |
| [7](#7d) | [126](README.md#7d) | **130** | 4 | 134 | 4 | 2.98507% |
| [8](#8d) | [240](README.md#8d) | **240** | 0 | 240 | — | — |
| [9](#9d) | [306](README.md#9d) | **360** | 54 | 363 | 3 | 0.82645% |
| [10](#10d) | [510](README.md#10d) | **547** | 37 | 553 | 6 | 1.08499% |
| [11](#11d) | [604](README.md#11d) | **858** | 254 | 868 | 10 | 1.15207% |
| [12](#12d) | [841](README.md#12d) | **1,336** | 495 | 1,355 | 19 | 1.40221% |
| [13](#13d) | [1,154](README.md#13d) | **2,031** | 877 | 2,064 | 33 | 1.59884% |
| [14](#14d) | [1,932](README.md#14d) | **3,102** | 1,170 | 3,174 | 72 | 2.26843% |
| [15](#15d) | [2,564](README.md#15d) | **4,714** | 2,150 | 4,853 | 139 | 2.86421% |
| [16](#16d) | [4,320](README.md#16d) | **7,117** | 2,797 | 7,320 | 203 | 2.77322% |
| [17](#17d) | [5,730](README.md#17d) | **10,824** | 5,094 | 10,978 | 154 | 1.40281% |
| [18](#18d) | [8,358](README.md#18d) | **16,292** | 7,934 | 16,406 | 114 | 0.69487% |
| [19](#19d) | [12,460](README.md#19d) | **24,305** | 11,845 | 24,417 | 112 | 0.45870% |
| [20](#20d) | [19,448](README.md#20d) | **36,098** | 16,650 | 36,195 | 97 | 0.26799% |
| [21](#21d) | [31,560](README.md#21d) | **53,414** | 21,854 | 53,524 | 110 | 0.20552% |
| [22](#22d) | [49,896](README.md#22d) | **80,619** | 30,723 | 80,810 | 191 | 0.23636% |
| [23](#23d) | [93,150](README.md#23d) | **122,065** | 28,915 | 122,351 | 286 | 0.23375% |
| [24](#24d) | [196,560](README.md#24d) | **196,560** | 0 | 196,560 | — | — |
| [25](#25d) | [197,601](README.md#25d) | **264,257** | 66,656 | 265,006 | 749 | 0.28264% |
| [26](#26d) | [201,236](README.md#26d) | **366,056** | 164,820 | 367,775 | 1,719 | 0.46741% |
| [27](#27d) | [210,108](README.md#27d) | **519,748** | 309,640 | 522,212 | 2,464 | 0.47184% |
| [28](#28d) | [225,072](README.md#28d) | **749,102** | 524,030 | 752,292 | 3,190 | 0.42404% |
| [29](#29d) | [232,936](README.md#29d) | **1,072,936** | 840,000 | 1,075,991 | 3,055 | 0.28392% |
| [30](#30d) | [249,860](README.md#30d) | **1,534,631** | 1,284,771 | 1,537,707 | 3,076 | 0.20004% |
| [31](#31d) | [277,618](README.md#31d) | **2,209,175** | 1,931,557 | 2,213,487 | 4,312 | 0.19481% |
| [32](#32d) | [431,848](README.md#32d) | **3,156,517** | 2,724,669 | 3,162,316 | 5,799 | 0.18338% |
| [33](#33d) | [442,810](README.md#33d) | **4,486,196** | 4,043,386 | 4,494,570 | 8,374 | 0.18631% |
| [34](#34d) | [457,348](README.md#34d) | **6,401,118** | 5,943,770 | 6,422,593 | 21,475 | 0.33437% |
| [35](#35d) | [486,996](README.md#35d) | **9,108,359** | 8,621,363 | 9,162,403 | 54,044 | 0.58985% |
| [36](#36d) | [547,720](README.md#36d) | **12,912,106** | 12,364,386 | 13,017,098 | 104,992 | 0.80657% |
| [37](#37d) | [602,192](README.md#37d) | **18,292,870** | 17,690,678 | 18,498,316 | 205,446 | 1.11062% |
| [38](#38d) | [775,548](README.md#38d) | **26,041,731** | 25,266,183 | 26,496,684 | 454,953 | 1.71702% |
| [39](#39d) | [1,017,236](README.md#39d) | **37,253,746** | 36,236,510 | 37,826,766 | 573,020 | 1.51485% |
| [40](#40d) | [1,355,696](README.md#40d) | **53,013,286** | 51,657,590 | 53,589,200 | 575,914 | 1.07468% |
| [41](#41d) | [1,460,172](README.md#41d) | **75,150,845** | 73,690,673 | 76,287,040 | 1,136,195 | 1.48937% |
| [42](#42d) | [1,994,419](README.md#42d) | **106,220,632** | 104,226,213 | 108,404,055 | 2,183,423 | 2.01415% |
| [43](#43d) | [2,947,230](README.md#43d) | **150,915,410** | 147,968,180 | 153,813,582 | 2,898,172 | 1.88421% |
| [44](#44d) | [4,940,980](README.md#44d) | **212,696,746** | 207,755,766 | 220,788,272 | 8,091,526 | 3.66484% |
| [45](#45d) | [7,672,846](README.md#45d) | **304,893,999** | 297,221,153 | 316,735,249 | 11,841,250 | 3.73853% |
| [46](#46d) | [13,387,797](README.md#46d) | **428,863,104** | 415,475,307 | 441,900,184 | 13,037,080 | 2.95023% |
| [47](#47d) | [23,766,960](README.md#47d) | **598,416,563** | 574,649,603 | 621,658,419 | 23,241,856 | 3.73869% |
| [48](#48d) | [52,416,000](README.md#48d) | **834,569,616** | 782,153,616 | 867,897,072 | 33,327,456 | 3.84002% |
| [49](#49d) | [52,432,507](README.md#49d) | **1,265,670,214** | 1,213,237,707 | 1,266,000,146 | 329,932 | 0.02606% |
| [50](#50d) | [52,465,521](README.md#50d) | **1,801,911,296** | 1,749,445,775 | 1,801,914,444 | 3,148 | 0.00017% |
| [51](#51d) | [52,515,036](README.md#51d) | **2,508,696,021** | 2,456,180,985 | 2,508,698,400 | 2,379 | 0.00009% |
| [52](#52d) | [52,613,990](README.md#52d) | **3,526,519,083** | 3,473,905,093 | 3,526,592,975 | 73,892 | 0.00210% |
| [53](#53d) | [52,745,772](README.md#53d) | **5,036,790,681** | 4,984,044,909 | 5,037,931,328 | 1,140,647 | 0.02264% |
| [54](#54d) | [53,009,145](README.md#54d) | **7,201,264,529** | 7,148,255,384 | 7,208,886,031 | 7,621,502 | 0.10572% |
| [55](#55d) | [53,452,369](README.md#55d) | **9,869,442,999** | 9,815,990,630 | 9,994,015,688 | 124,572,689 | 1.24647% |
| [56](#56d) | [54,383,079](README.md#56d) | **13,655,019,216** | 13,600,636,137 | 13,890,134,640 | 235,115,424 | 1.69268% |
| [57](#57d) | [54,919,358](README.md#57d) | **18,819,922,868** | 18,765,003,510 | 18,892,931,453 | 73,008,585 | 0.38643% |
| [58](#58d) | [56,562,233](README.md#58d) | **25,826,345,441** | 25,769,783,208 | 25,902,451,228 | 76,105,787 | 0.29382% |
| [59](#59d) | [58,603,942](README.md#59d) | **36,137,346,713** | 36,078,742,771 | 36,226,627,636 | 89,280,923 | 0.24645% |
| [60](#60d) | [91,455,752](README.md#60d) | **50,968,590,651** | 50,877,134,899 | 51,003,168,537 | 34,577,886 | 0.06780% |
| [61](#61d) | [133,619,738](README.md#61d) | **70,203,569,331** | 70,069,949,593 | 70,233,864,561 | 30,295,230 | 0.04313% |
| [62](#62d) | [192,253,092](README.md#62d) | **96,946,167,980** | 96,753,914,888 | 96,960,846,254 | 14,678,274 | 0.01514% |
| [63](#63d) | [256,280,626](README.md#63d) | **135,737,939,173** | 135,481,658,547 | 135,764,403,104 | 26,463,931 | 0.01949% |
| [64](#64d) | [449,150,112](README.md#64d) | **192,180,482,183** | 191,731,332,071 | 192,262,501,350 | 82,019,167 | 0.04266% |
| [65](#65d) | [456,326,306](README.md#65d) | **270,626,858,121** | 270,170,531,815 | 270,809,537,041 | 182,678,920 | 0.06746% |
| [66](#66d) | [468,221,094](README.md#66d) | **369,673,148,132** | 369,204,927,038 | 375,034,798,318 | 5,361,650,186 | 1.42964% |
| [67](#67d) | [487,660,716](README.md#67d) | **509,254,682,365** | 508,767,021,649 | 519,917,479,617 | 10,662,797,252 | 2.05086% |
| [68](#68d) | [523,992,248](README.md#68d) | **699,389,877,109** | 698,865,884,861 | 704,998,128,824 | 5,608,251,715 | 0.79550% |
| [69](#69d) | [780,388,888](README.md#69d) | **966,345,622,307** | 965,565,233,419 | 972,378,142,553 | 6,032,520,246 | 0.62039% |
| [70](#70d) | [1,361,151,808](README.md#70d) | **1,363,992,538,089** | 1,362,631,386,281 | 1,364,063,600,860 | 71,062,771 | 0.00521% |
| [71](#71d) | [2,623,656,288](README.md#71d) | **1,869,085,043,760** | 1,866,461,387,472 | 1,869,091,941,986 | 6,898,226 | 0.00037% |
| [72](#72d) | [6,218,175,600](README.md#72d) | **2,545,567,277,222** | 2,539,349,101,622 | 2,545,617,287,927 | 50,010,705 | 0.00196% |
| [73](#73d) | [6,218,449,010](README.md#73d) | **3,491,823,908,741** | 3,485,605,459,731 | 3,491,984,930,941 | 161,022,200 | 0.00461% |
| [74](#74d) | [6,218,995,830](README.md#74d) | **4,857,198,210,079** | 4,850,979,214,249 | 4,857,481,386,490 | 283,176,411 | 0.00583% |
| [75](#75d) | [6,219,816,924](README.md#75d) | **6,852,628,694,209** | 6,846,408,877,285 | 6,852,831,275,159 | 202,580,950 | 0.00296% |
| [76](#76d) | [6,221,459,976](README.md#76d) | **9,599,206,115,675** | 9,592,984,655,699 | 9,610,490,960,822 | 11,284,845,147 | 0.11742% |
| [77](#77d) | [6,223,602,120](README.md#77d) | **13,065,886,504,921** | 13,059,662,902,801 | 13,271,027,619,478 | 205,141,114,557 | 1.54578% |
| [78](#78d) | [6,227,401,200](README.md#78d) | **17,880,787,883,210** | 17,874,560,482,010 | 18,391,454,457,794 | 510,666,574,584 | 2.77665% |
| [79](#79d) | [6,233,904,106](README.md#79d) | **24,586,523,478,249** | 24,580,289,574,143 | 24,995,537,246,149 | 409,013,767,900 | 1.63635% |
| [80](#80d) | [6,246,307,680](README.md#80d) | **34,241,474,271,440** | 34,235,227,963,760 | 34,701,084,083,393 | 459,609,811,953 | 1.32448% |
| [81](#81d) | [6,252,789,569](README.md#81d) | **47,826,828,721,925** | 47,820,575,932,356 | 47,837,146,276,863 | 10,317,554,938 | 0.02157% |
| [82](#82d) | [6,270,956,424](README.md#82d) | **64,793,173,597,336** | 64,786,902,640,912 | 64,804,865,871,430 | 11,692,274,094 | 0.01804% |
| [83](#83d) | [6,279,504,178](README.md#83d) | **87,466,858,578,649** | 87,460,579,074,471 | 87,473,564,463,012 | 6,705,884,363 | 0.00767% |
| [84](#84d) | [6,292,855,461](README.md#84d) | **119,498,868,114,331** | 119,492,575,258,870 | 119,511,470,125,888 | 12,602,011,557 | 0.01054% |
| [85](#85d) | [6,300,121,943](README.md#85d) | **165,533,799,118,582** | 165,527,498,996,639 | 165,558,040,629,679 | 24,241,511,097 | 0.01464% |
| [86](#86d) | [8,033,409,760](README.md#86d) | **233,244,617,772,573** | 233,236,584,362,813 | 233,333,161,506,162 | 88,543,733,589 | 0.03795% |
| [87](#87d) | [8,186,967,312](README.md#87d) | **326,148,499,306,766** | 326,140,312,339,454 | 326,733,249,278,277 | 584,749,971,511 | 0.17897% |
| [88](#88d) | [13,448,341,516](README.md#88d) | **441,960,815,024,297** | 441,947,366,682,781 | 448,985,879,580,729 | 7,025,064,556,432 | 1.56465% |
| [89](#89d) | [15,187,022,354](README.md#89d) | **601,597,407,418,662** | 601,582,220,396,308 | 622,923,974,705,339 | 21,326,567,286,677 | 3.42362% |
| [90](#90d) | [22,257,594,908](README.md#90d) | **826,133,989,954,386** | 826,111,732,359,478 | 850,500,547,811,701 | 24,366,557,857,315 | 2.86497% |
| [91](#91d) | [25,924,645,212](README.md#91d) | **1,159,312,004,632,999** | 1,159,286,079,987,787 | 1,183,941,484,995,850 | 24,629,480,362,851 | 2.08030% |
| [92](#92d) | [34,514,701,416](README.md#92d) | **1,606,750,267,076,411** | 1,606,715,752,374,995 | 1,606,771,678,994,076 | 21,411,917,665 | 0.00133% |
| [93](#93d) | [49,547,941,880](README.md#93d) | **2,162,213,599,478,124** | 2,162,164,051,536,244 | 2,162,236,507,977,720 | 22,908,499,596 | 0.00106% |
| [94](#94d) | [78,452,051,192](README.md#94d) | **2,899,670,179,653,557** | 2,899,591,727,602,365 | 2,899,676,456,438,364 | 6,276,784,807 | 0.00022% |
| [95](#95d) | [117,106,757,232](README.md#95d) | **3,944,814,953,165,814** | 3,944,697,846,408,582 | 3,944,898,201,387,178 | 83,248,221,364 | 0.00211% |
| [96](#96d) | [209,315,424,288](README.md#96d) | **5,452,865,595,710,216** | 5,452,656,280,285,928 | 5,452,873,172,126,473 | 7,576,416,257 | 0.00014% |

## History

The **formula** tag dates a theorem evaluated here. **Documented** dates the cited source. The original result may be older. **Comparison** marks the retrospective LP baseline. Only bold decreases count in the 2026 race. Source links in the method column open the paper, data or commit. The [CSV](upper-chronology.csv) preserves Moscow timestamps when available.

[Early history and notation](UPPER_SOURCES.md) &emsp; [Source index](#sources)

### 1D

**τ(1) = 2** &emsp; [Initial upper bound of 2][elementary] &emsp; [Lower history](README.md#1d)

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 2D

**τ(2) = 6** &emsp; [Initial upper bound of 6][elementary] &emsp; [Lower history](README.md#2d)

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 3D

**τ(3) = 12** &emsp; [Initial upper bound of 14][caps] &emsp; [Lower history](README.md#3d)

In 1694 [Newton and Gregory](CHRONOLOGY.md#newton) discussed whether a thirteenth sphere would fit. The proof came in 1953.

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1943 | L. Fejes Tóth (via Musin & Tarasov v2) | [Separation of 14 points][fejes] | 14 | 13 | 1 |
| 1953 | Schütte & van der Waerden | [Exclusion of 13 points][schutte-van-der-waerden-1953] | 13 | 12 | 1 |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 4D

**τ(4) = 24** &emsp; [Initial upper bound of 34][caps] &emsp; [Lower history](README.md#4d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 34 | 32 | 2 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 32 | 26 | 6 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 26 | 25 | 1 |
| 2003-09-26 | O. R. Musin v1 | [Extended LP method][musin-2003] | 25 | 24 | 1 |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 5D

**40 ≤ τ(5) ≤ 43** &emsp; [Initial upper bound of 77][caps] &emsp; [Lower history](README.md#5d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 77 | 60 | 17 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 60 | 48 | 12 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 48 | 46 | 2 |
| 2006-08-16 | Bachoc & Vallentin v1 | [Three-point SDP][bachoc-vallentin-2008] | 46 | 45 | 1 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 45 | 44 | 1 |
| 2026-10-27 | T. S. Tomar | [Zenodo preprint][tomar-2026-kissing] | 44 | 43 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 6D

**72 ≤ τ(6) ≤ 75** &emsp; [Initial upper bound of 170][caps] &emsp; [Lower history](README.md#6d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 170 | 107 | 63 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 107 | 85 | 22 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 85 | 84 | 1 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 84 | 82 | 2 |
| 2006-08-16 | Bachoc & Vallentin v1 | [Three-point SDP][bachoc-vallentin-2008] | 82 | 78 | 4 |
| 2024-04-29 | de Laat, Leijenhorst & de Muinck Keizer v1 | [Four-point SDP][de-laat-leijenhorst-de-muinck-keizer-2024] | 78 | 77 | 1 |
| 2026-11-12 | T. S. Tomar | [Zenodo preprint][tomar-2026-kissing-c] | 77 | 76 | **1** |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 5][wave5] | 76 | 75 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 7D

**126 ≤ τ(7) ≤ 130** &emsp; [Initial upper bound of 368][caps] &emsp; [Lower history](README.md#7d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 368 | 184 | 184 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 184 | 146 | 38 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 146 | 142 | 4 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 142 | 140 | 2 |
| 2006-08-16 | Bachoc & Vallentin v1 | [Three-point SDP][bachoc-vallentin-2008] | 140 | 135 | 5 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 135 | 134 | 1 |
| 2026-11-06 | T. S. Tomar | [Zenodo preprint][tomar-2026-kissing-b] | 134 | 132 | **2** |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 5][wave5] | 132 | 130 | **2** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 8D

**τ(8) = 240** &emsp; [Initial upper bound of 788][caps] &emsp; [Lower history](README.md#8d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 788 | 309 | 479 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 309 | 244 | 65 |
| 1979 | Levenshtein and Odlyzko & Sloane (via Boyvalenkov et al. v1) | [Independent linear programming proofs][exact] | 244 | 240 | 4 |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 9D

**306 ≤ τ(9) ≤ 360** &emsp; [Initial upper bound of 1,673][caps] &emsp; [Lower history](README.md#9d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 1,673 | 508 | 1,165 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 508 | 401 | 107 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 401 | 384 | 17 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 384 | 380 | 4 |
| 2002 | Vsemirnov & Rzhevskii | [Exclusion of 380 points][vsemirnov-rzhevskii-2002] | 380 | 379 | 1 |
| 2006-08-16 | Bachoc & Vallentin v1 | [Three-point SDP][bachoc-vallentin-2008] | 379 | 366 | 13 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 366 | 364 | 2 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 364 | 363 | 1 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 5][wave5] | 363 | 361 | **2** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][2eb9210-neighbors] | 361 | 360 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 10D

**510 ≤ τ(10) ≤ 547** &emsp; [Initial upper bound of 3,527][caps] &emsp; [Lower history](README.md#10d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 3,527 | 825 | 2,702 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 825 | 648 | 177 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 648 | 605 | 43 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 605 | 595 | 10 |
| 2005-01-27 | F. Pfender v1 | [Additional inequalities][pfender-2005] | 595 | 594 | 1 |
| 2006-08-16 | Bachoc & Vallentin v1 | [Three-point SDP][bachoc-vallentin-2008] | 594 | 567 | 27 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 567 | 556 | 11 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 556 | 554 | 2 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 554 | 553 | 1 |
| 2026-11-13 | U. Nyam-Osor | [Zenodo preprint][nyam-osor-2026] | 553 | 552 | **1** |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 5][wave5] | 552 | 550 | **2** |
| 2026-12-27 | Alexey Kravatskiy | [Bisector caps][1062b11-bisectors] | 550 | 548 | **2** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 548 | 547 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 11D

**604 ≤ τ(11) ≤ 858** &emsp; [Initial upper bound of 7,399][caps] &emsp; [Lower history](README.md#11d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 7,399 | 1,322 | 6,077 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 1,322 | 1,035 | 287 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 1,035 | 945 | 90 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 945 | 915 | 30 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 915 | 873 | 42 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 873 | 870 | 3 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 870 | 869 | 1 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 869 | 868 | 1 |
| 2026-11-14 | U. Nyam-Osor | [Zenodo preprint][nyam-osor-2026-c] | 868 | 867 | **1** |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 5][wave5] | 867 | 866 | **1** |
| 2026-12-14 | Qiyuan Gu | [Extended SDP results][gu2] | 866 | 865 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Bisector caps][dc07048-bisectors] | 865 | 864 | **1** |
| 2026-12-27 | Alexey Kravatskiy | [Bisector caps][1062b11-bisectors] | 864 | 860 | **4** |
| 2026-12-27 | Alexey Kravatskiy | [Bisector caps][3c89889-bisectors] | 860 | 859 | **1** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 859 | 858 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 12D

**841 ≤ τ(12) ≤ 1,336** &emsp; [Initial upper bound of 15,455][caps] &emsp; [Lower history](README.md#12d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 15,455 | 2,097 | 13,358 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 2,097 | 1,637 | 460 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 1,637 | 1,478 | 159 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 1,478 | 1,416 | 62 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 1,416 | 1,362 | 54 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 1,362 | 1,357 | 5 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 1,357 | 1,356 | 1 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 1,356 | 1,355 | 1 |
| 2026-12-05 | Cai, Jiang, Luo & Yu | [Rational SDP certificate, degree 23][cai12d23] | 1,355 | 1,354 | **1** |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 5][wave5] | 1,354 | 1,352 | **2** |
| 2026-12-14 | Qiyuan Gu | [Extended SDP results][gu2] | 1,352 | 1,347 | **5** |
| 2026-12-26 | Alexey Kravatskiy | [Bisector caps][38fbf12-bisectors] | 1,347 | 1,346 | **1** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 1,346 | 1,336 | **10** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 13D

**1,154 ≤ τ(13) ≤ 2,031** &emsp; [Initial upper bound of 32,171][caps] &emsp; [Lower history](README.md#13d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 32,171 | 3,298 | 28,873 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 3,298 | 2,569 | 729 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 2,569 | 2,328 | 241 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 2,328 | 2,233 | 95 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 2,233 | 2,080 | 153 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 2,080 | 2,069 | 11 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 2,069 | 2,066 | 3 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 2,066 | 2,064 | 2 |
| 2026-12-04 | K. Hashimoto | [Rational SDD-SOS certificates][hashimoto-2026-spherical-codes] | 2,064 | 2,063 | **1** |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4][wave4] | 2,063 | 2,062 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Bisector caps][38fbf12-bisectors] | 2,062 | 2,052 | **10** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 2,052 | 2,031 | **21** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 14D

**1,932 ≤ τ(14) ≤ 3,102** &emsp; [Initial upper bound of 66,765][caps] &emsp; [Lower history](README.md#14d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 66,765 | 5,149 | 61,616 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 5,149 | 4,003 | 1,146 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 4,003 | 3,546 | 457 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 3,546 | 3,492 | 54 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 3,492 | 3,202 | 290 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 3,202 | 3,183 | 19 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 3,183 | 3,177 | 6 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 3,177 | 3,174 | 3 |
| 2026-12-04 | K. Hashimoto | [Rational SDD-SOS certificates][hashimoto-2026-spherical-codes] | 3,174 | 3,173 | **1** |
| 2026-12-08 | Chance Kremer | [Three-point SDP, wave 1][wave1] | 3,173 | 3,172 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Bisector caps][38fbf12-bisectors] | 3,172 | 3,153 | **19** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 3,153 | 3,102 | **51** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 15D

**2,564 ≤ τ(15) ≤ 4,714** &emsp; [Initial upper bound of 138,204][caps] &emsp; [Lower history](README.md#15d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 138,204 | 7,989 | 130,215 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 7,989 | 6,198 | 1,791 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 6,198 | 5,460 | 738 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 5,460 | 5,431 | 29 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 5,431 | 4,893 | 538 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 4,893 | 4,866 | 27 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 4,866 | 4,858 | 8 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 4,858 | 4,853 | 5 |
| 2026-12-06 | Chance Kremer | [Three-point SDP, initial][initial] | 4,853 | 4,852 | **1** |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 2][wave2] | 4,852 | 4,851 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Bisector caps][38fbf12-bisectors] | 4,851 | 4,815 | **36** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 4,815 | 4,714 | **101** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 16D

**4,320 ≤ τ(16) ≤ 7,117** &emsp; [Initial upper bound of 285,446][caps] &emsp; [Lower history](README.md#16d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 285,446 | 12,327 | 273,119 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 12,327 | 9,544 | 2,783 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 9,544 | 8,364 | 1,180 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 8,364 | 8,313 | 51 |
| 2005-01-27 | F. Pfender v1 | [Additional inequalities][pfender-2005] | 8,313 | 8,312 | 1 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 8,312 | 7,432 | 880 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 7,432 | 7,355 | 77 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 7,355 | 7,332 | 23 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 7,332 | 7,320 | 12 |
| 2026-11-14 | U. Nyam-Osor | [Zenodo preprint][nyam-osor-2026-b] | 7,320 | 7,319 | **1** |
| 2026-12-06 | Chance Kremer | [Three-point SDP, initial][initial] | 7,319 | 7,316 | **3** |
| 2026-12-08 | Cai, Jiang, Luo & Yu | [Rational SDP certificate, degree 24][cai16d24] | 7,316 | 7,314 | **2** |
| 2026-12-10 | Cai, Jiang, Luo & Yu | [Rational SDP certificate, degree 25][cai16d25] | 7,314 | 7,313 | **1** |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4][wave4] | 7,313 | 7,312 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][a122e8f-legacy] | 7,312 | 7,311 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Bisector caps][38fbf12-bisectors] | 7,311 | 7,272 | **39** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 7,272 | 7,117 | **155** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 17D

**5,730 ≤ τ(17) ≤ 10,824** &emsp; [Initial upper bound of 588,408][caps] &emsp; [Lower history](README.md#17d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 588,408 | 18,926 | 569,482 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 18,926 | 14,628 | 4,298 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 14,628 | 12,373 | 2,255 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 12,373 | 12,215 | 158 |
| 2005-01-27 | F. Pfender v1 | [Additional inequalities][pfender-2005] | 12,215 | 12,210 | 5 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 12,210 | 11,333 | 877 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 11,333 | 11,072 | 261 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 11,072 | 11,014 | 58 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 11,014 | 10,978 | 36 |
| 2026-12-04 | K. Hashimoto | [Rational SDD-SOS certificates][hashimoto-2026-spherical-codes] | 10,978 | 10,974 | **4** |
| 2026-12-06 | Chance Kremer | [Three-point SDP, initial][initial] | 10,974 | 10,966 | **8** |
| 2026-12-08 | Cai, Jiang, Luo & Yu | [Rational SDP certificate, degree 24][cai17d24] | 10,966 | 10,957 | **9** |
| 2026-12-09 | Cai, Jiang, Luo & Yu | [Rational SDP certificate, degree 25][cai17d25] | 10,957 | 10,954 | **3** |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4][wave4] | 10,954 | 10,951 | **3** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 10,951 | 10,950 | **1** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 10,950 | 10,824 | **126** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 18D

**8,358 ≤ τ(18) ≤ 16,292** &emsp; [Initial upper bound of 1,210,821][caps] &emsp; [Lower history](README.md#18d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 1,210,821 | 28,932 | 1,181,889 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 28,932 | 22,324 | 6,608 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 22,324 | 18,199 | 4,125 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 18,199 | 17,877 | 322 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 17,877 | 17,034 | 843 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 17,034 | 16,572 | 462 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 16,572 | 16,469 | 103 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 16,469 | 16,406 | 63 |
| 2026-12-06 | Chance Kremer | [Three-point SDP, initial][initial] | 16,406 | 16,393 | **13** |
| 2026-12-08 | Chance Kremer | [Three-point SDP, wave 1][wave1] | 16,393 | 16,380 | **13** |
| 2026-12-09 | Cai, Jiang, Luo & Yu | [Rational SDP certificate, degree 25][cai18d25] | 16,380 | 16,375 | **5** |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4][wave4] | 16,375 | 16,369 | **6** |
| 2026-12-14 | Qiyuan Gu | [Extended SDP results][gu2] | 16,369 | 16,368 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 16,368 | 16,366 | **2** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 16,366 | 16,292 | **74** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 19D

**12,460 ≤ τ(19) ≤ 24,305** &emsp; [Initial upper bound of 2,487,778][caps] &emsp; [Lower history](README.md#19d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 2,487,778 | 44,052 | 2,443,726 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 44,052 | 33,940 | 10,112 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 33,940 | 26,771 | 7,169 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 26,771 | 25,901 | 870 |
| 1994 | P. G. Boyvalenkov | [Further LP restrictions][boyvalenkov-1994] | 25,901 | 25,900 | 1 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 25,900 | 25,636 | 264 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 25,636 | 24,812 | 824 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 24,812 | 24,575 | 237 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 24,575 | 24,417 | 158 |
| 2026-12-08 | Chance Kremer | [Three-point SDP, wave 1][wave1] | 24,417 | 24,378 | **39** |
| 2026-12-09 | Cai, Jiang, Luo & Yu | [Rational SDP certificate, degree 25][cai19d25] | 24,378 | 24,372 | **6** |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4][wave4] | 24,372 | 24,368 | **4** |
| 2026-12-14 | Qiyuan Gu | [Retained SDP terms][gu1] | 24,368 | 24,366 | **2** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][9a57e30-legacy] | 24,366 | 24,365 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 24,365 | 24,364 | **1** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 24,364 | 24,305 | **59** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 20D

**19,448 ≤ τ(20) ≤ 36,098** &emsp; [Initial upper bound of 5,104,370][caps] &emsp; [Lower history](README.md#20d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 5,104,370 | 66,838 | 5,037,532 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 66,838 | 51,421 | 15,417 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 51,421 | 39,655 | 11,766 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 39,655 | 37,974 | 1,681 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 37,974 | 37,844 | 130 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 37,844 | 36,764 | 1,080 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 36,764 | 36,402 | 362 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 36,402 | 36,195 | 207 |
| 2026-12-08 | Chance Kremer | [Three-point SDP, wave 1][wave1] | 36,195 | 36,128 | **67** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d25fe7b-legacy] | 36,128 | 36,127 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 36,127 | 36,125 | **2** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 36,125 | 36,098 | **27** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 21D

**31,560 ≤ τ(21) ≤ 53,414** &emsp; [Initial upper bound of 10,459,975][caps] &emsp; [Lower history](README.md#21d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 10,459,975 | 101,085 | 10,358,890 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 101,085 | 77,664 | 23,421 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 77,664 | 59,693 | 17,971 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 59,693 | 56,852 | 2,841 |
| 1994 | P. G. Boyvalenkov | [Further LP restrictions][boyvalenkov-1994] | 56,852 | 56,851 | 1 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 56,851 | 56,079 | 772 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 56,079 | 54,584 | 1,495 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 54,584 | 53,878 | 706 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 53,878 | 53,524 | 354 |
| 2026-12-08 | Chance Kremer | [Three-point SDP, wave 1][wave1] | 53,524 | 53,423 | **101** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 53,423 | 53,422 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][c885d9a-legacy] | 53,422 | 53,421 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 53,421 | 53,419 | **2** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 53,419 | 53,414 | **5** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 22D

**49,896 ≤ τ(22) ≤ 80,619** &emsp; [Initial upper bound of 21,410,545][caps] &emsp; [Lower history](README.md#22d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 21,410,545 | 152,430 | 21,258,115 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 152,430 | 116,965 | 35,465 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 116,965 | 88,391 | 28,574 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 88,391 | 86,537 | 1,854 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 86,537 | 84,922 | 1,615 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 84,922 | 82,340 | 2,582 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 82,340 | 81,376 | 964 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 81,376 | 80,810 | 566 |
| 2026-12-08 | Chance Kremer | [Three-point SDP, wave 1][wave1] | 80,810 | 80,638 | **172** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 80,638 | 80,634 | **4** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d25fe7b-legacy] | 80,634 | 80,633 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 80,633 | 80,629 | **4** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 80,629 | 80,619 | **10** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 23D

**93,150 ≤ τ(23) ≤ 122,065** &emsp; [Initial upper bound of 43,780,148][caps] &emsp; [Lower history](README.md#23d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 43,780,148 | 229,241 | 43,550,907 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 229,241 | 175,696 | 53,545 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 175,696 | 130,340 | 45,356 |
| 1979 | Odlyzko & Sloane | [Linear programming][odlyzko-sloane-1979] | 130,340 | 128,096 | 2,244 |
| 1994 | P. G. Boyvalenkov | [Further LP restrictions][boyvalenkov-1994] | 128,096 | 128,095 | 1 |
| 2009-02-06 | Mittelmann & Vallentin v1 | [SDP of degree 12][mittelmann-vallentin-2009-v1] | 128,095 | 127,323 | 772 |
| 2009-05-04 | Mittelmann & Vallentin v2 | [SDP through degree 14][mittelmann-vallentin-2009] | 127,323 | 124,416 | 2,907 |
| 2016-09-16 | Machado & de Oliveira Filho v1 | [High-precision SDP][machado-oliveira-2018] | 124,416 | 123,328 | 1,088 |
| 2022-02-24 | Leijenhorst & de Laat v1 | [Clustered low-rank SDP][leijenhorst-de-laat-2022] | 123,328 | 122,351 | 977 |
| 2026-12-08 | Chance Kremer | [Three-point SDP, wave 1][wave1] | 122,351 | 122,092 | **259** |
| 2026-12-14 | Qiyuan Gu | [Retained SDP terms][gu1] | 122,092 | 122,084 | **8** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][a122e8f-legacy] | 122,084 | 122,083 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 122,083 | 122,076 | **7** |
| 2026-12-27 | Alexey Kravatskiy | [Projected neighbors][1c50ed2-neighbors] | 122,076 | 122,065 | **11** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 24D

**τ(24) = 196,560** &emsp; [Initial upper bound of 89,437,026][caps] &emsp; [Lower history](README.md#24d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 89,437,026 | 343,910 | 89,093,116 |
| 1978-09 | Coxeter / Böröczky | [Simplex density bound][boroczky-1978] | 343,910 | 263,285 | 80,625 |
| 1979 | Levenshtein and Odlyzko & Sloane (via Boyvalenkov et al. v1) | [Independent linear programming proofs][exact] | 263,285 | 196,560 | 66,725 |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 25D

**197,601 ≤ τ(25) ≤ 264,257** &emsp; [Initial upper bound of 182,549,900][caps] &emsp; [Lower history](README.md#25d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 182,549,900 | 514,765 | 182,035,135 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 514,765 | 393,669 | 121,096 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 393,669 | 282,687 | 110,982 |
| 1993-08 | Boyvalenkov & Dodunekov | [Refined LP polynomials][boyvalenkov-dodunekov] | 282,687 | 278,364 | 4,323 |
| *documented* 1999 | Conway & Sloane via Pfender v2 | [Two-point LP][pfender-lp] | 278,364 | 278,363 | 1 |
| 2005-01-27 | F. Pfender v1 | [Additional inequalities][pfender-2005] | 278,363 | 278,083 | 280 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 278,083 | 265,006 | 13,077 |
| 2026-12-08 | Chance Kremer | [Three-point SDP, wave 1][wave1] | 265,006 | 264,296 | **710** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 264,296 | 264,281 | **15** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 264,281 | 264,266 | **15** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 264,266 | 264,261 | **5** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 264,261 | 264,257 | **4** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 26D

**201,236 ≤ τ(26) ≤ 366,056** &emsp; [Initial upper bound of 372,305,567][caps] &emsp; [Lower history](README.md#26d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 372,305,567 | 768,885 | 371,536,682 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 768,885 | 587,419 | 181,466 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 587,419 | 403,767 | 183,652 |
| 1993-08 | Boyvalenkov & Dodunekov | [Refined LP polynomials][boyvalenkov-dodunekov] | 403,767 | 396,976 | 6,791 |
| *documented* 1999 | Conway & Sloane via Pfender v2 | [Two-point LP][pfender-lp] | 396,976 | 396,974 | 2 |
| 2005-01-27 | F. Pfender v1 | [Additional inequalities][pfender-2005] | 396,974 | 396,447 | 527 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 396,447 | 367,775 | 28,672 |
| 2026-12-08 | Chance Kremer | [Three-point SDP, wave 1][wave1] | 367,775 | 366,121 | **1,654** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 366,121 | 366,102 | **19** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 366,102 | 366,088 | **14** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 366,088 | 366,076 | **12** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 366,076 | 366,056 | **20** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 27D

**210,108 ≤ τ(27) ≤ 519,748** &emsp; [Initial upper bound of 758,747,592][caps] &emsp; [Lower history](README.md#27d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 758,747,592 | 1,146,216 | 757,601,376 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 1,146,216 | 874,863 | 271,353 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 874,863 | 575,641 | 299,222 |
| 1993-08 | Boyvalenkov & Dodunekov | [Refined LP polynomials][boyvalenkov-dodunekov] | 575,641 | 560,690 | 14,951 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 560,690 | 522,212 | 38,478 |
| 2026-12-08 | Chance Kremer | [Three-point SDP, wave 1][wave1] | 522,212 | 521,195 | **1,017** |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 2][wave2] | 521,195 | 519,809 | **1,386** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 519,809 | 519,758 | **51** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 519,758 | 519,757 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 519,757 | 519,755 | **2** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 519,755 | 519,748 | **7** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 28D

**225,072 ≤ τ(28) ≤ 749,102** &emsp; [Initial upper bound of 1,545,248,411][caps] &emsp; [Lower history](README.md#28d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 1,545,248,411 | 1,705,627 | 1,543,542,784 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 1,705,627 | 1,300,666 | 404,961 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 1,300,666 | 823,484 | 477,182 |
| 1993-08 | Boyvalenkov & Dodunekov | [Refined LP polynomials][boyvalenkov-dodunekov] | 823,484 | 790,708 | 32,776 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 790,708 | 752,292 | 38,416 |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 3][wave3] | 752,292 | 749,409 | **2,883** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 749,409 | 749,121 | **288** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 749,121 | 749,119 | **2** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 749,119 | 749,112 | **7** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 749,112 | 749,102 | **10** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 29D

**232,936 ≤ τ(29) ≤ 1,072,936** &emsp; [Initial upper bound of 3,145,019,395][caps] &emsp; [Lower history](README.md#29d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 3,145,019,395 | 2,533,768 | 3,142,485,627 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 2,533,768 | 1,930,527 | 603,241 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 1,930,527 | 1,189,516 | 741,011 |
| 1993-08 | Boyvalenkov & Dodunekov | [Refined LP polynomials][boyvalenkov-dodunekov] | 1,189,516 | 1,130,873 | 58,643 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 1,130,873 | 1,075,991 | 54,882 |
| 2026-12-08 | Chance Kremer | [Three-point SDP, wave 1][wave1] | 1,075,991 | 1,075,058 | **933** |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 2][wave2] | 1,075,058 | 1,073,065 | **1,993** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 1,073,065 | 1,072,949 | **116** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 1,072,949 | 1,072,948 | **1** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 1,072,948 | 1,072,947 | **1** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 1,072,947 | 1,072,936 | **11** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 30D

**249,860 ≤ τ(30) ≤ 1,534,631** &emsp; [Initial upper bound of 6,397,217,596][caps] &emsp; [Lower history](README.md#30d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 6,397,217,596 | 3,758,050 | 6,393,459,546 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 3,758,050 | 2,860,992 | 897,058 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 2,860,992 | 1,749,877 | 1,111,115 |
| 1993-08 | Boyvalenkov & Dodunekov | [Refined LP polynomials][boyvalenkov-dodunekov] | 1,749,877 | 1,653,914 | 95,963 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 1,653,914 | 1,537,707 | 116,207 |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 2][wave2] | 1,537,707 | 1,535,145 | **2,562** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 1,535,145 | 1,534,672 | **473** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 1,534,672 | 1,534,666 | **6** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 1,534,666 | 1,534,649 | **17** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 1,534,649 | 1,534,631 | **18** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 31D

**277,618 ≤ τ(31) ≤ 2,209,175** &emsp; [Initial upper bound of 13,005,246,069][caps] &emsp; [Lower history](README.md#31d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 13,005,246,069 | 5,565,631 | 12,999,680,438 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 5,565,631 | 4,233,797 | 1,331,834 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 4,233,797 | 2,544,312 | 1,689,485 |
| 1993-08 | Boyvalenkov & Dodunekov | [Refined LP polynomials][boyvalenkov-dodunekov] | 2,544,312 | 2,442,779 | 101,533 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 2,442,779 | 2,213,487 | 229,292 |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 3][wave3] | 2,213,487 | 2,211,182 | **2,305** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 2,211,182 | 2,209,208 | **1,974** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 2,209,208 | 2,209,202 | **6** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 2,209,202 | 2,209,188 | **14** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 2,209,188 | 2,209,175 | **13** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 32D

**431,848 ≤ τ(32) ≤ 3,156,517** &emsp; [Initial upper bound of 26,425,362,350][caps] &emsp; [Lower history](README.md#32d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 26,425,362,350 | 8,231,170 | 26,417,131,180 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 8,231,170 | 6,256,830 | 1,974,340 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 6,256,830 | 3,675,672 | 2,581,158 |
| 1993-08 | Boyvalenkov & Dodunekov | [Refined LP polynomials][boyvalenkov-dodunekov] | 3,675,672 | 3,525,159 | 150,513 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 3,525,159 | 3,162,316 | 362,843 |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 2][wave2] | 3,162,316 | 3,157,062 | **5,254** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 3,157,062 | 3,156,581 | **481** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 3,156,581 | 3,156,565 | **16** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 3,156,565 | 3,156,552 | **13** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 3,156,552 | 3,156,517 | **35** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 33D

**442,810 ≤ τ(33) ≤ 4,486,196** &emsp; [Initial upper bound of 53,667,592,533][caps] &emsp; [Lower history](README.md#33d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 53,667,592,533 | 12,157,375 | 53,655,435,158 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 12,157,375 | 9,234,729 | 2,922,646 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 9,234,729 | 5,435,486 | 3,799,243 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 5,435,486 | 4,494,570 | 940,916 |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 2][wave2] | 4,494,570 | 4,488,275 | **6,295** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 4,488,275 | 4,486,401 | **1,874** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 4,486,401 | 4,486,364 | **37** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 4,486,364 | 4,486,251 | **113** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 4,486,251 | 4,486,196 | **55** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 34D

**457,348 ≤ τ(34) ≤ 6,401,118** &emsp; [Initial upper bound of 108,944,341,137][caps] &emsp; [Lower history](README.md#34d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 108,944,341,137 | 17,934,191 | 108,926,406,946 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 17,934,191 | 13,613,540 | 4,320,651 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 13,613,540 | 7,708,395 | 5,905,145 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 7,708,395 | 6,422,593 | 1,285,802 |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 2][wave2] | 6,422,593 | 6,415,039 | **7,554** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 6,415,039 | 6,408,358 | **6,681** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 6,408,358 | 6,402,491 | **5,867** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 6,402,491 | 6,401,588 | **903** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 6,401,588 | 6,401,118 | **470** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 35D

**486,996 ≤ τ(35) ≤ 9,108,359** &emsp; [Initial upper bound of 221,059,995,248][caps] &emsp; [Lower history](README.md#35d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 221,059,995,248 | 26,425,143 | 221,033,570,105 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 26,425,143 | 20,045,836 | 6,379,307 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 20,045,836 | 10,814,753 | 9,231,083 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 10,814,753 | 9,162,403 | 1,652,350 |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 2][wave2] | 9,162,403 | 9,129,495 | **32,908** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 9,129,495 | 9,110,559 | **18,936** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 9,110,559 | 9,108,879 | **1,680** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 9,108,879 | 9,108,609 | **270** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 9,108,609 | 9,108,359 | **250** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 36D

**547,720 ≤ τ(36) ≤ 12,912,106** &emsp; [Initial upper bound of 448,372,630,098][caps] &emsp; [Lower history](README.md#36d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 448,372,630,098 | 38,893,225 | 448,333,736,873 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 38,893,225 | 29,485,604 | 9,407,621 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 29,485,604 | 15,139,956 | 14,345,648 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 15,139,956 | 13,017,098 | 2,122,858 |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 2][wave2] | 13,017,098 | 12,987,549 | **29,549** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 12,987,549 | 12,914,734 | **72,815** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 12,914,734 | 12,913,680 | **1,054** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 12,913,680 | 12,912,796 | **884** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 12,912,796 | 12,912,106 | **690** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 37D

**602,192 ≤ τ(37) ≤ 18,292,870** &emsp; [Initial upper bound of 909,078,034,484][caps] &emsp; [Lower history](README.md#37d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 909,078,034,484 | 57,184,307 | 909,020,850,177 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 57,184,307 | 43,326,462 | 13,857,845 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 43,326,462 | 21,249,596 | 22,076,866 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 21,249,596 | 18,498,316 | 2,751,280 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4][wave4] | 18,498,316 | 18,346,983 | **151,333** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 18,346,983 | 18,332,877 | **14,106** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 18,332,877 | 18,298,795 | **34,082** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 18,298,795 | 18,295,395 | **3,400** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 18,295,395 | 18,292,870 | **2,525** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 38D

**775,548 ≤ τ(38) ≤ 26,041,731** &emsp; [Initial upper bound of 1,842,490,536,101][caps] &emsp; [Lower history](README.md#38d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 1,842,490,536,101 | 83,994,211 | 1,842,406,541,890 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 83,994,211 | 63,602,820 | 20,391,391 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 63,602,820 | 30,064,145 | 33,538,675 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 30,064,145 | 26,496,684 | 3,567,461 |
| 2026-12-09 | Chance Kremer | [Three-point SDP, wave 3][wave3] | 26,496,684 | 26,346,940 | **149,744** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 26,346,940 | 26,061,649 | **285,291** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 26,061,649 | 26,046,144 | **15,505** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 26,046,144 | 26,045,031 | **1,113** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 26,045,031 | 26,041,731 | **3,300** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 39D

**1,017,236 ≤ τ(39) ≤ 37,253,746** &emsp; [Initial upper bound of 3,733,013,871,501][caps] &emsp; [Lower history](README.md#39d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 3,733,013,871,501 | 123,257,393 | 3,732,890,614,108 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 123,257,393 | 93,282,544 | 29,974,849 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 93,282,544 | 43,178,460 | 50,104,084 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 43,178,460 | 37,826,766 | 5,351,694 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4b][wave4b] | 37,826,766 | 37,486,355 | **340,411** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 37,486,355 | 37,262,308 | **224,047** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 37,262,308 | 37,260,066 | **2,242** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 37,260,066 | 37,256,616 | **3,450** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 37,256,616 | 37,253,746 | **2,870** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 40D

**1,355,696 ≤ τ(40) ≤ 53,013,286** &emsp; [Initial upper bound of 7,560,869,797,890][caps] &emsp; [Lower history](README.md#40d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 7,560,869,797,890 | 180,712,287 | 7,560,689,085,603 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 180,712,287 | 136,692,486 | 44,019,801 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 136,692,486 | 63,102,780 | 73,589,706 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 63,102,780 | 53,589,200 | 9,513,580 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4][wave4] | 53,589,200 | 53,564,135 | **25,065** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 53,564,135 | 53,163,832 | **400,303** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 53,163,832 | 53,038,080 | **125,752** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][9a57e30-legacy] | 53,038,080 | 53,027,000 | **11,080** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 53,027,000 | 53,015,686 | **11,314** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 53,015,686 | 53,013,286 | **2,400** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 41D

**1,460,172 ≤ τ(41) ≤ 75,150,845** &emsp; [Initial upper bound of 15,309,067,993,775][caps] &emsp; [Lower history](README.md#41d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 15,309,067,993,775 | 264,723,191 | 15,308,803,270,584 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 264,723,191 | 200,136,893 | 64,586,298 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 200,136,893 | 89,333,061 | 110,803,832 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 89,333,061 | 76,287,040 | 13,046,021 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4][wave4] | 76,287,040 | 76,092,464 | **194,576** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 76,092,464 | 75,693,698 | **398,766** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 75,693,698 | 75,169,000 | **524,698** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][9a57e30-legacy] | 75,169,000 | 75,154,500 | **14,500** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 75,154,500 | 75,153,373 | **1,127** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 75,153,373 | 75,150,848 | **2,525** |
| 2026-12-30 | Alexey Kravatskiy | [Fixed matrices at smaller sizes][a82fe18-reused] | 75,150,848 | 75,150,845 | **3** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 42D

**1,994,419 ≤ τ(42) ≤ 106,220,632** &emsp; [Initial upper bound of 30,988,252,994,317][caps] &emsp; [Lower history](README.md#42d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 30,988,252,994,317 | 387,474,494 | 30,987,865,519,823 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 387,474,494 | 292,795,670 | 94,678,824 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 292,795,670 | 128,850,876 | 163,944,794 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 128,850,876 | 108,404,055 | 20,446,821 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4][wave4] | 108,404,055 | 106,919,591 | **1,484,464** |
| 2026-12-14 | Qiyuan Gu | [Retained SDP terms][gu1] | 106,919,591 | 106,531,936 | **387,655** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 106,531,936 | 106,456,831 | **75,105** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 106,456,831 | 106,390,751 | **66,080** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][9a57e30-legacy] | 106,390,751 | 106,250,000 | **140,751** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 106,250,000 | 106,242,035 | **7,965** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 106,242,035 | 106,220,635 | **21,400** |
| 2026-12-30 | Alexey Kravatskiy | [Fixed matrices at smaller sizes][a82fe18-reused] | 106,220,635 | 106,220,632 | **3** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 43D

**2,947,230 ≤ τ(43) ≤ 150,915,410** &emsp; [Initial upper bound of 62,707,983,309,870][caps] &emsp; [Lower history](README.md#43d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 62,707,983,309,870 | 566,705,090 | 62,707,416,604,780 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 566,705,090 | 428,028,537 | 138,676,553 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 428,028,537 | 185,798,334 | 242,230,203 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 185,798,334 | 153,813,582 | 31,984,752 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4][wave4] | 153,813,582 | 153,703,238 | **110,344** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 153,703,238 | 152,809,387 | **893,851** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 152,809,387 | 151,020,570 | **1,788,817** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][9a57e30-legacy] | 151,020,570 | 150,960,000 | **60,570** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 150,960,000 | 150,947,410 | **12,590** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 150,947,410 | 150,915,410 | **32,000** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 44D

**4,940,980 ≤ τ(44) ≤ 212,696,746** &emsp; [Initial upper bound of 126,862,016,199,660][caps] &emsp; [Lower history](README.md#44d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 126,862,016,199,660 | 828,226,150 | 126,861,187,973,510 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 828,226,150 | 625,267,607 | 202,958,543 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 625,267,607 | 258,337,380 | 366,930,227 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 258,337,380 | 220,788,272 | 37,549,108 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4b][wave4b] | 220,788,272 | 219,273,067 | **1,515,205** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 219,273,067 | 213,523,086 | **5,749,981** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 213,523,086 | 213,074,125 | **448,961** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][9a57e30-legacy] | 213,074,125 | 212,930,000 | **144,125** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 212,930,000 | 212,786,746 | **143,254** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 212,786,746 | 212,696,746 | **90,000** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 45D

**7,672,846 ≤ τ(45) ≤ 304,893,999** &emsp; [Initial upper bound of 256,583,469,129,206][caps] &emsp; [Lower history](README.md#45d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 256,583,469,129,206 | 1,209,574,392 | 256,582,259,554,814 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 1,209,574,392 | 912,762,663 | 296,811,729 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 912,762,663 | 357,539,235 | 555,223,428 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 357,539,235 | 316,735,249 | 40,803,986 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4b][wave4b] | 316,735,249 | 313,338,129 | **3,397,120** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 313,338,129 | 305,760,626 | **7,577,503** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 305,760,626 | 305,324,303 | **436,323** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][9a57e30-legacy] | 305,324,303 | 305,205,000 | **119,303** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 305,205,000 | 305,045,000 | **160,000** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 305,045,000 | 304,894,000 | **151,000** |
| 2026-12-30 | Alexey Kravatskiy | [Fixed matrices at smaller sizes][a82fe18-reused] | 304,894,000 | 304,893,999 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 46D

**13,387,797 ≤ τ(46) ≤ 428,863,104** &emsp; [Initial upper bound of 518,822,655,063,388][caps] &emsp; [Lower history](README.md#46d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 518,822,655,063,388 | 1,765,310,652 | 518,820,889,752,736 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 1,765,310,652 | 1,331,561,622 | 433,749,030 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 1,331,561,622 | 494,750,448 | 836,811,174 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 494,750,448 | 441,900,184 | 52,850,264 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4b][wave4b] | 441,900,184 | 432,000,814 | **9,899,370** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 432,000,814 | 431,453,713 | **547,101** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 431,453,713 | 429,932,406 | **1,521,307** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][9a57e30-legacy] | 429,932,406 | 429,330,000 | **602,406** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 429,330,000 | 429,008,107 | **321,893** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 429,008,107 | 428,863,107 | **145,000** |
| 2026-12-30 | Alexey Kravatskiy | [Fixed matrices at smaller sizes][a82fe18-reused] | 428,863,107 | 428,863,104 | **3** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 47D

**23,766,960 ≤ τ(47) ≤ 598,416,563** &emsp; [Initial upper bound of 1,048,834,531,796,411][caps] &emsp; [Lower history](README.md#47d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 1,048,834,531,796,411 | 2,574,701,490 | 1,048,831,957,094,921 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 2,574,701,490 | 1,941,279,532 | 633,421,958 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 1,941,279,532 | 687,679,671 | 1,253,599,861 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 687,679,671 | 621,658,419 | 66,021,252 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4b][wave4b] | 621,658,419 | 600,426,299 | **21,232,120** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 600,426,299 | 600,268,411 | **157,888** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 600,268,411 | 599,075,082 | **1,193,329** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][9a57e30-legacy] | 599,075,082 | 598,700,000 | **375,082** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 598,700,000 | 598,589,566 | **110,434** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 598,589,566 | 598,416,566 | **173,000** |
| 2026-12-30 | Alexey Kravatskiy | [Fixed matrices at smaller sizes][a82fe18-reused] | 598,416,566 | 598,416,563 | **3** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 48D

**52,416,000 ≤ τ(48) ≤ 834,569,616** &emsp; [Initial upper bound of 2,119,810,850,666,181][caps] &emsp; [Lower history](README.md#48d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 2,119,810,850,666,181 | 3,752,851,076 | 2,119,807,097,815,105 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 3,752,851,076 | 2,828,456,424 | 924,394,652 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 2,828,456,424 | 965,383,821 | 1,863,072,603 |
| *documented* 2026-08-26 | Leijenhorst & de Laat | [Cohn table, ref. 10][august] | 965,383,821 | 867,897,072 | 97,486,749 |
| 2026-12-12 | Chance Kremer | [Three-point SDP, wave 4b][wave4b] | 867,897,072 | 847,279,348 | **20,617,724** |
| 2026-12-17 | Chance Kremer | [December 17 certificates][dec17] | 847,279,348 | 846,960,383 | **318,965** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][d8cac52-legacy] | 846,960,383 | 840,594,531 | **6,365,852** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][9a57e30-legacy] | 840,594,531 | 836,250,000 | **4,344,531** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][c87dc5a-legacy] | 836,250,000 | 835,210,000 | **1,040,000** |
| 2026-12-26 | Alexey Kravatskiy | [Three-point certificate][4c8060c-legacy] | 835,210,000 | 834,580,000 | **630,000** |
| 2026-12-26 | Alexey Kravatskiy | [Coupled three-point SDP][56279d4-edges] | 834,580,000 | 834,573,813 | **6,187** |
| 2026-12-27 | Alexey Kravatskiy | [Refined coupled SDP][642144d-refined] | 834,573,813 | 834,570,813 | **3,000** |
| 2026-12-30 | Alexey Kravatskiy | [Fixed matrices at smaller sizes][a82fe18-reused] | 834,570,813 | 834,569,616 | **1,197** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 49D

**52,432,507 ≤ τ(49) ≤ 1,265,670,214** &emsp; [Initial upper bound of 4,283,446,691,292,410][caps] &emsp; [Lower history](README.md#49d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 4,283,446,691,292,410 | 5,466,826,702 | 4,283,441,224,465,708 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 5,466,826,702 | 4,118,661,071 | 1,348,165,631 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 4,118,661,071 | 1,378,785,054 | 2,739,876,017 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 1,378,785,054 | 1,266,000,146 | 112,784,908 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 1,266,000,146 | 1,265,727,508 | **272,638** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 1,265,727,508 | 1,265,670,214 | **57,294** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 50D

**52,465,521 ≤ τ(50) ≤ 1,801,911,296** &emsp; [Initial upper bound of 8,653,654,152,146,263][caps] &emsp; [Lower history](README.md#50d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 8,653,654,152,146,263 | 7,959,009,115 | 8,653,646,193,137,148 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 7,959,009,115 | 5,994,012,994 | 1,964,996,121 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 5,994,012,994 | 1,987,637,535 | 4,006,375,459 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 1,987,637,535 | 1,801,914,444 | 185,723,091 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 1,801,914,444 | 1,801,911,976 | **2,468** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 1,801,911,976 | 1,801,911,298 | **678** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 1,801,911,298 | 1,801,911,296 | **2** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 51D

**52,515,036 ≤ τ(51) ≤ 2,508,696,021** &emsp; [Initial upper bound of 17,479,104,550,855,502][caps] &emsp; [Lower history](README.md#51d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 17,479,104,550,855,502 | 11,580,892,114 | 17,479,092,969,963,388 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 11,580,892,114 | 8,718,538,973 | 2,862,353,141 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 8,718,538,973 | 2,796,756,192 | 5,921,782,781 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 2,796,756,192 | 2,508,698,400 | 288,057,792 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 2,508,698,400 | 2,508,696,666 | **1,734** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 2,508,696,666 | 2,508,696,023 | **643** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 2,508,696,023 | 2,508,696,021 | **2** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 52D

**52,613,990 ≤ τ(52) ≤ 3,526,519,083** &emsp; [Initial upper bound of 35,298,452,072,301,035][caps] &emsp; [Lower history](README.md#52d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 35,298,452,072,301,035 | 16,841,989,960 | 35,298,435,230,311,075 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 16,841,989,960 | 12,674,854,186 | 4,167,135,774 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 12,674,854,186 | 4,018,247,730 | 8,656,606,456 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 4,018,247,730 | 3,526,592,975 | 491,654,755 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 3,526,592,975 | 3,526,526,782 | **66,193** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 3,526,526,782 | 3,526,519,084 | **7,698** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 3,526,519,084 | 3,526,519,083 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 53D

**52,745,772 ≤ τ(53) ≤ 5,036,790,681** &emsp; [Initial upper bound of 71,270,883,476,369,071][caps] &emsp; [Lower history](README.md#53d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 71,270,883,476,369,071 | 24,480,580,934 | 71,270,858,995,788,137 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 24,480,580,934 | 18,417,207,643 | 6,063,373,291 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 18,417,207,643 | 5,703,095,252 | 12,714,112,391 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 5,703,095,252 | 5,037,931,328 | 665,163,924 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 5,037,931,328 | 5,037,102,300 | **829,028** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 5,037,102,300 | 5,036,790,777 | **311,523** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 5,036,790,777 | 5,036,790,681 | **96** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 54D

**53,009,145 ≤ τ(54) ≤ 7,201,264,529** &emsp; [Initial upper bound of 143,877,079,167,219,857][caps] &emsp; [Lower history](README.md#54d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 143,877,079,167,219,857 | 35,566,001,946 | 143,877,043,601,217,911 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 35,566,001,946 | 26,748,167,069 | 8,817,834,877 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 26,748,167,069 | 7,855,316,735 | 18,892,850,334 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 7,855,316,735 | 7,208,886,031 | 646,430,704 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 7,208,886,031 | 7,201,653,301 | **7,232,730** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 7,201,653,301 | 7,201,272,624 | **380,677** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 7,201,272,624 | 7,201,264,529 | **8,095** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 55D

**53,452,369 ≤ τ(55) ≤ 9,869,442,999** &emsp; [Initial upper bound of 290,400,189,543,971,828][caps] &emsp; [Lower history](README.md#55d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 290,400,189,543,971,828 | 51,646,517,377 | 290,400,137,897,454,451 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 51,646,517,377 | 38,829,442,457 | 12,817,074,920 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 38,829,442,457 | 10,775,793,010 | 28,053,649,447 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 10,775,793,010 | 9,994,015,688 | 781,777,322 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 9,994,015,688 | 9,877,764,095 | **116,251,593** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 9,877,764,095 | 9,869,455,894 | **8,308,201** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 9,869,455,894 | 9,869,443,000 | **12,894** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 9,869,443,000 | 9,869,442,999 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 56D

**54,383,079 ≤ τ(56) ≤ 13,655,019,216** &emsp; [Initial upper bound of 586,044,591,005,243,516][caps] &emsp; [Lower history](README.md#56d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 586,044,591,005,243,516 | 74,962,998,541 | 586,044,516,042,244,975 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 74,962,998,541 | 56,341,996,335 | 18,621,002,206 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 56,341,996,335 | 14,785,261,395 | 41,556,734,940 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 14,785,261,395 | 13,890,134,640 | 895,126,755 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 13,890,134,640 | 13,692,233,958 | **197,900,682** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 13,692,233,958 | 13,655,045,833 | **37,188,125** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 13,655,045,833 | 13,655,019,217 | **26,616** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 13,655,019,217 | 13,655,019,216 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 57D

**54,919,358 ≤ τ(57) ≤ 18,819,922,868** &emsp; [Initial upper bound of 1,182,484,457,787,617,279][caps] &emsp; [Lower history](README.md#57d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 1,182,484,457,787,617,279 | 108,757,608,299 | 1,182,484,349,030,008,980 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 108,757,608,299 | 81,717,290,092 | 27,040,318,207 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 81,717,290,092 | 20,381,651,566 | 61,335,638,526 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 20,381,651,566 | 18,892,931,453 | 1,488,720,113 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 18,892,931,453 | 18,845,963,565 | **46,967,888** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 18,845,963,565 | 18,819,931,734 | **26,031,831** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 18,819,931,734 | 18,819,922,868 | **8,866** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 58D

**56,562,233 ≤ τ(58) ≤ 25,826,345,441** &emsp; [Initial upper bound of 2,385,578,053,627,090,079][caps] &emsp; [Lower history](README.md#58d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 2,385,578,053,627,090,079 | 157,719,598,058 | 2,385,577,895,907,492,021 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 157,719,598,058 | 118,471,173,510 | 39,248,424,548 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 118,471,173,510 | 28,376,750,509 | 90,094,423,001 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 28,376,750,509 | 25,902,451,228 | 2,474,299,281 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 25,902,451,228 | 25,851,685,239 | **50,765,989** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 25,851,685,239 | 25,826,350,320 | **25,334,919** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 25,826,350,320 | 25,826,345,441 | **4,879** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 59D

**58,603,942 ≤ τ(59) ≤ 36,137,346,713** &emsp; [Initial upper bound of 4,812,020,901,912,932,034][caps] &emsp; [Lower history](README.md#59d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 4,812,020,901,912,932,034 | 228,628,932,717 | 4,812,020,673,283,999,317 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 228,628,932,717 | 171,685,839,901 | 56,943,092,816 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 171,685,839,901 | 40,181,595,110 | 131,504,244,791 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 40,181,595,110 | 36,226,627,636 | 3,954,967,474 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 36,226,627,636 | 36,173,467,652 | **53,159,984** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 36,173,467,652 | 36,137,352,666 | **36,114,986** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 36,137,352,666 | 36,137,346,713 | **5,953** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 60D

**91,455,752 ≤ τ(60) ≤ 50,968,590,651** &emsp; [Initial upper bound of 9,705,082,331,732,865,394][caps] &emsp; [Lower history](README.md#60d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 9,705,082,331,732,865,394 | 331,285,269,088 | 9,705,082,000,447,596,306 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 331,285,269,088 | 248,705,314,120 | 82,579,954,968 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 248,705,314,120 | 57,773,222,635 | 190,932,091,485 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 57,773,222,635 | 51,003,168,537 | 6,770,054,098 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 51,003,168,537 | 50,981,748,850 | **21,419,687** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 50,981,748,850 | 50,968,606,702 | **13,142,148** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 50,968,606,702 | 50,968,606,699 | **3** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 50,968,606,699 | 50,968,590,653 | **16,046** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 50,968,590,653 | 50,968,590,651 | **2** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 61D

**133,619,738 ≤ τ(61) ≤ 70,203,569,331** &emsp; [Initial upper bound of 19,570,901,912,072,712,819][caps] &emsp; [Lower history](README.md#61d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 19,570,901,912,072,712,819 | 479,848,431,136 | 19,570,901,432,224,281,683 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 479,848,431,136 | 360,138,808,909 | 119,709,622,227 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 360,138,808,909 | 80,656,166,588 | 279,482,642,321 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 80,656,166,588 | 70,233,864,561 | 10,422,302,027 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 70,233,864,561 | 70,208,257,367 | **25,607,194** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 70,208,257,367 | 70,203,596,885 | **4,660,482** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 70,203,596,885 | 70,203,569,349 | **27,536** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 70,203,569,349 | 70,203,569,331 | **18** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 62D

**192,253,092 ≤ τ(62) ≤ 96,946,167,980** &emsp; [Initial upper bound of 39,460,656,533,807,727,532][caps] &emsp; [Lower history](README.md#62d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 39,460,656,533,807,727,532 | 694,772,138,714 | 39,460,655,839,035,588,818 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 694,772,138,714 | 521,307,851,036 | 173,464,287,678 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 521,307,851,036 | 114,901,290,600 | 406,406,560,436 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 114,901,290,600 | 96,960,846,254 | 17,940,444,346 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 96,960,846,254 | 96,949,601,396 | **11,244,858** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 96,949,601,396 | 96,946,168,825 | **3,432,571** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 96,946,168,825 | 96,946,167,981 | **844** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 96,946,167,981 | 96,946,167,980 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 63D

**256,280,626 ≤ τ(63) ≤ 135,737,939,173** &emsp; [Initial upper bound of 79,553,901,272,786,072,510][caps] &emsp; [Lower history](README.md#63d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 79,553,901,272,786,072,510 | 1,005,592,817,961 | 79,553,900,267,193,254,549 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 1,005,592,817,961 | 754,332,914,974 | 251,259,902,987 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 754,332,914,974 | 162,988,131,392 | 591,344,783,582 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 162,988,131,392 | 135,764,403,104 | 27,223,728,288 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 135,764,403,104 | 135,741,514,151 | **22,888,953** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 135,741,514,151 | 135,737,941,640 | **3,572,511** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 135,737,941,640 | 135,737,939,174 | **2,466** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 135,737,939,174 | 135,737,939,173 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 64D

**449,150,112 ≤ τ(64) ≤ 192,180,482,183** &emsp; [Initial upper bound of 160,362,987,250,788,592,138][caps] &emsp; [Lower history](README.md#64d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 160,362,987,250,788,592,138 | 1,454,950,582,655 | 160,362,985,795,838,009,483 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 1,454,950,582,655 | 1,091,141,421,129 | 363,809,161,526 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 1,091,141,421,129 | 223,255,863,376 | 867,885,557,753 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 223,255,863,376 | 192,262,501,350 | 30,993,362,026 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 192,262,501,350 | 192,189,731,429 | **72,769,921** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 192,189,731,429 | 192,180,520,746 | **9,210,683** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 192,180,520,746 | 192,180,520,744 | **2** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 192,180,520,744 | 192,180,482,184 | **38,560** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 192,180,482,184 | 192,180,482,183 | **1** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 65D

**456,326,306 ≤ τ(65) ≤ 270,626,858,121** &emsp; [Initial upper bound of 323,216,827,041,956,533,951][caps] &emsp; [Lower history](README.md#65d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 323,216,827,041,956,533,951 | 2,104,385,357,357 | 323,216,824,937,571,176,594 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 2,104,385,357,357 | 1,577,802,877,025 | 526,582,480,332 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 1,577,802,877,025 | 304,377,095,269 | 1,273,425,781,756 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 304,377,095,269 | 270,809,537,041 | 33,567,558,228 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 270,809,537,041 | 270,694,350,860 | **115,186,181** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 270,694,350,860 | 270,626,889,837 | **67,461,023** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 270,626,889,837 | 270,626,889,799 | **38** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 270,626,889,799 | 270,626,889,777 | **22** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 270,626,889,777 | 270,626,860,070 | **29,707** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 270,626,860,070 | 270,626,858,121 | **1,949** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 66D

**468,221,094 ≤ τ(66) ≤ 369,673,148,132** &emsp; [Initial upper bound of 651,377,222,724,253,480,038][caps] &emsp; [Lower history](README.md#66d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 651,377,222,724,253,480,038 | 3,042,689,798,159 | 651,377,219,681,563,681,879 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 3,042,689,798,159 | 2,280,775,221,316 | 761,914,576,843 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 2,280,775,221,316 | 414,767,105,879 | 1,866,008,115,437 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 414,767,105,879 | 375,034,798,318 | 39,732,307,561 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 375,034,798,318 | 369,953,536,269 | **5,081,262,049** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 369,953,536,269 | 369,673,164,123 | **280,372,146** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 369,673,164,123 | 369,673,163,967 | **156** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 369,673,163,967 | 369,673,148,132 | **15,835** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 67D

**487,660,716 ≤ τ(67) ≤ 509,254,682,365** &emsp; [Initial upper bound of 1,312,567,036,672,957,268,975][caps] &emsp; [Lower history](README.md#67d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 1,312,567,036,672,957,268,975 | 4,397,944,039,413 | 1,312,567,032,275,013,229,562 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 4,397,944,039,413 | 3,295,902,867,612 | 1,102,041,171,801 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 3,295,902,867,612 | 567,309,809,788 | 2,728,593,057,824 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 567,309,809,788 | 519,917,479,617 | 47,392,330,171 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 519,917,479,617 | 510,314,842,491 | **9,602,637,126** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 510,314,842,491 | 509,254,696,209 | **1,060,146,282** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 509,254,696,209 | 509,254,683,126 | **13,083** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 509,254,683,126 | 509,254,682,365 | **761** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 68D

**523,992,248 ≤ τ(68) ≤ 699,389,877,109** &emsp; [Initial upper bound of 2,644,613,488,847,394,612,792][caps] &emsp; [Lower history](README.md#68d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 2,644,613,488,847,394,612,792 | 6,354,851,175,754 | 2,644,613,482,492,543,437,038 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 6,354,851,175,754 | 4,761,375,729,756 | 1,593,475,445,998 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 4,761,375,729,756 | 782,645,348,487 | 3,978,730,381,269 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 782,645,348,487 | 704,998,128,824 | 77,647,219,663 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 704,998,128,824 | 700,478,762,634 | **4,519,366,190** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 700,478,762,634 | 699,389,908,839 | **1,088,853,795** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 699,389,908,839 | 699,389,908,818 | **21** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 699,389,908,818 | 699,389,908,803 | **15** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 699,389,908,803 | 699,389,881,597 | **27,206** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 699,389,881,597 | 699,389,877,109 | **4,488** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 69D

**780,388,888 ≤ τ(69) ≤ 966,345,622,307** &emsp; [Initial upper bound of 5,327,900,681,361,680,899,921][caps] &emsp; [Lower history](README.md#69d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 5,327,900,681,361,680,899,921 | 9,179,702,614,324 | 5,327,900,672,181,978,285,597 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 9,179,702,614,324 | 6,876,388,763,948 | 2,303,313,850,376 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 6,876,388,763,948 | 1,095,839,810,847 | 5,780,548,953,101 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 1,095,839,810,847 | 972,378,142,553 | 123,461,668,294 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 972,378,142,553 | 967,234,140,393 | **5,144,002,160** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 967,234,140,393 | 966,345,622,331 | **888,518,062** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 966,345,622,331 | 966,345,622,317 | **14** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 966,345,622,317 | 966,345,622,307 | **10** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 70D

**1,361,151,808 ≤ τ(70) ≤ 1,363,992,538,089** &emsp; [Initial upper bound of 10,732,590,865,635,307,316,227][caps] &emsp; [Lower history](README.md#70d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 10,732,590,865,635,307,316,227 | 13,256,323,583,361 | 10,732,590,852,378,983,732,866 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 13,256,323,583,361 | 9,928,003,844,605 | 3,328,319,738,756 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 9,928,003,844,605 | 1,571,333,613,850 | 8,356,670,230,755 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 1,571,333,613,850 | 1,364,063,600,860 | 207,270,012,990 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 1,364,063,600,860 | 1,364,022,340,069 | **41,260,791** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 1,364,022,340,069 | 1,363,992,540,132 | **29,799,937** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 1,363,992,540,132 | 1,363,992,538,125 | **2,007** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 1,363,992,538,125 | 1,363,992,538,089 | **36** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 71D

**2,623,656,288 ≤ τ(71) ≤ 1,869,085,043,760** &emsp; [Initial upper bound of 21,617,668,749,200,104,227,609][caps] &emsp; [Lower history](README.md#71d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 21,617,668,749,200,104,227,609 | 19,137,817,012,272 | 21,617,668,730,062,287,215,337 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 19,137,817,012,272 | 14,329,811,435,185 | 4,808,005,577,087 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 14,329,811,435,185 | 2,190,351,361,885 | 12,139,460,073,300 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 2,190,351,361,885 | 1,869,091,941,986 | 321,259,419,899 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 1,869,091,941,986 | 1,869,085,625,085 | **6,316,901** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 1,869,085,625,085 | 1,869,085,044,336 | **580,749** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 1,869,085,044,336 | 1,869,085,044,016 | **320** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 1,869,085,044,016 | 1,869,085,043,762 | **254** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 1,869,085,043,762 | 1,869,085,043,760 | **2** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 72D

**6,218,175,600 ≤ τ(72) ≤ 2,545,567,277,222** &emsp; [Initial upper bound of 43,538,173,527,787,742,357,079][caps] &emsp; [Lower history](README.md#72d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 43,538,173,527,787,742,357,079 | 27,621,033,806,877 | 43,538,173,500,166,708,550,202 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 27,621,033,806,877 | 20,677,564,034,310 | 6,943,469,772,567 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 20,677,564,034,310 | 3,082,879,504,282 | 17,594,684,530,028 |
| *documented* 2026-08-26 | H. Cohn (table) | [Archived 72D row][august72] | 3,082,879,504,282 | 2,545,617,287,927 | 537,262,216,355 |
| 2026-10-29 | Alexey Kravatskiy | [Conditional cap inequality][cap72] | 2,545,617,287,927 | 2,545,610,861,876 | **6,426,051** |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 2,545,610,861,876 | 2,545,570,257,244 | **40,604,632** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 2,545,570,257,244 | 2,545,567,277,226 | **2,980,018** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 2,545,567,277,226 | 2,545,567,277,222 | **4** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 73D

**6,218,449,010 ≤ τ(73) ≤ 3,491,823,908,741** &emsp; [Initial upper bound of 87,677,831,857,125,206,293,785][caps] &emsp; [Lower history](README.md#73d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 87,677,831,857,125,206,293,785 | 39,853,729,379,546 | 87,677,831,817,271,476,914,239 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 39,853,729,379,546 | 29,829,215,687,586 | 10,024,513,691,960 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 29,829,215,687,586 | 4,413,647,006,528 | 25,415,568,681,058 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 4,413,647,006,528 | 3,491,984,930,941 | 921,662,075,587 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 3,491,984,930,941 | 3,491,829,371,978 | **155,558,963** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 3,491,829,371,978 | 3,491,823,908,852 | **5,463,126** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 3,491,823,908,852 | 3,491,823,908,851 | **1** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 3,491,823,908,851 | 3,491,823,908,850 | **1** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 3,491,823,908,850 | 3,491,823,908,741 | **109** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 74D

**6,218,995,830 ≤ τ(74) ≤ 4,857,198,210,079** &emsp; [Initial upper bound of 176,550,430,253,020,258,474,980][caps] &emsp; [Lower history](README.md#74d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 176,550,430,253,020,258,474,980 | 57,488,722,362,166 | 176,550,430,195,531,536,112,814 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 57,488,722,362,166 | 43,020,051,858,007 | 14,468,670,504,159 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 43,020,051,858,007 | 6,031,544,790,960 | 36,988,507,067,047 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 6,031,544,790,960 | 4,857,481,386,490 | 1,174,063,404,470 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 4,857,481,386,490 | 4,857,206,414,111 | **274,972,379** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 4,857,206,414,111 | 4,857,198,210,162 | **8,203,949** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 4,857,198,210,162 | 4,857,198,210,102 | **60** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 4,857,198,210,102 | 4,857,198,210,088 | **14** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 4,857,198,210,088 | 4,857,198,210,079 | **9** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 75D

**6,219,816,924 ≤ τ(75) ≤ 6,852,628,694,209** &emsp; [Initial upper bound of 355,474,318,804,601,060,532,646][caps] &emsp; [Lower history](README.md#75d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 355,474,318,804,601,060,532,646 | 82,905,629,082,440 | 355,474,318,721,695,431,450,206 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 82,905,629,082,440 | 62,028,262,091,117 | 20,877,366,991,323 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 62,028,262,091,117 | 8,191,221,581,275 | 53,837,040,509,842 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 8,191,221,581,275 | 6,852,831,275,159 | 1,338,390,306,116 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 6,852,831,275,159 | 6,852,637,837,118 | **193,438,041** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 6,852,637,837,118 | 6,852,628,694,261 | **9,142,857** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 6,852,628,694,261 | 6,852,628,694,209 | **52** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 76D

**6,221,459,976 ≤ τ(76) ≤ 9,599,206,115,675** &emsp; [Initial upper bound of 715,664,045,322,199,608,730,111][caps] &emsp; [Lower history](README.md#76d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 715,664,045,322,199,608,730,111 | 119,529,735,270,543 | 715,664,045,202,669,873,459,568 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 119,529,735,270,543 | 89,413,011,927,281 | 30,116,723,343,262 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 89,413,011,927,281 | 11,101,741,127,932 | 78,311,270,799,349 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 11,101,741,127,932 | 9,610,490,960,822 | 1,491,250,167,110 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 9,610,490,960,822 | 9,599,302,420,233 | **11,188,540,589** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 9,599,302,420,233 | 9,599,206,170,281 | **96,249,952** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 9,599,206,170,281 | 9,599,206,169,205 | **1,076** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 9,599,206,169,205 | 9,599,206,115,693 | **53,512** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 9,599,206,115,693 | 9,599,206,115,675 | **18** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 77D

**6,223,602,120 ≤ τ(77) ≤ 13,065,886,504,921** &emsp; [Initial upper bound of 1,440,697,127,622,805,631,617,814][caps] &emsp; [Lower history](README.md#77d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 1,440,697,127,622,805,631,617,814 | 172,290,473,736,377 | 1,440,697,127,450,515,157,881,437 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 172,290,473,736,377 | 128,856,696,776,938 | 43,433,776,959,439 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 128,856,696,776,938 | 15,077,015,047,161 | 113,779,681,729,777 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 15,077,015,047,161 | 13,271,027,619,478 | 1,805,987,427,683 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 13,271,027,619,478 | 13,075,396,565,073 | **195,631,054,405** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 13,075,396,565,073 | 13,065,886,510,331 | **9,510,054,742** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 13,065,886,510,331 | 13,065,886,510,017 | **314** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 13,065,886,510,017 | 13,065,886,510,016 | **1** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 13,065,886,510,016 | 13,065,886,504,983 | **5,033** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 13,065,886,504,983 | 13,065,886,504,921 | **62** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 78D

**6,227,401,200 ≤ τ(78) ≤ 17,880,787,883,210** &emsp; [Initial upper bound of 2,900,011,170,706,451,362,971,705][caps] &emsp; [Lower history](README.md#78d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 2,900,011,170,706,451,362,971,705 | 248,280,509,669,221 | 2,900,011,170,458,170,853,302,484 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 248,280,509,669,221 | 185,656,880,653,216 | 62,623,629,016,005 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 185,656,880,653,216 | 20,607,782,876,946 | 165,049,097,776,270 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 20,607,782,876,946 | 18,391,454,457,794 | 2,216,328,419,152 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 18,391,454,457,794 | 17,919,168,736,143 | **472,285,721,651** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 17,919,168,736,143 | 17,880,787,962,357 | **38,380,773,786** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 17,880,787,962,357 | 17,880,787,961,998 | **359** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 17,880,787,961,998 | 17,880,787,883,210 | **78,788** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 79D

**6,233,904,106 ≤ τ(79) ≤ 24,586,523,478,249** &emsp; [Initial upper bound of 5,837,018,498,841,561,120,031,520][caps] &emsp; [Lower history](README.md#79d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 5,837,018,498,841,561,120,031,520 | 357,703,041,628,006 | 5,837,018,498,483,858,078,403,514 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 357,703,041,628,006 | 267,433,260,940,512 | 90,269,780,687,494 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 267,433,260,940,512 | 28,501,825,815,102 | 238,931,435,125,410 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 28,501,825,815,102 | 24,995,537,246,149 | 3,506,288,568,953 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 24,995,537,246,149 | 24,647,366,372,055 | **348,170,874,094** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 24,647,366,372,055 | 24,586,524,114,298 | **60,842,257,757** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 24,586,524,114,298 | 24,586,524,087,569 | **26,729** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 24,586,524,087,569 | 24,586,524,068,308 | **19,261** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 24,586,524,068,308 | 24,586,523,478,382 | **589,926** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 24,586,523,478,382 | 24,586,523,478,249 | **133** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 80D

**6,246,307,680 ≤ τ(80) ≤ 34,241,474,271,440** &emsp; [Initial upper bound of 11,747,562,959,505,662,822,807,779][caps] &emsp; [Lower history](README.md#80d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 11,747,562,959,505,662,822,807,779 | 515,233,117,555,193 | 11,747,562,958,990,429,705,252,586 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 515,233,117,555,193 | 385,143,473,193,684 | 130,089,644,361,509 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 385,143,473,193,684 | 40,181,968,229,720 | 344,961,504,963,964 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 40,181,968,229,720 | 34,701,084,083,393 | 5,480,884,146,327 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 34,701,084,083,393 | 34,303,845,026,423 | **397,239,056,970** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 34,303,845,026,423 | 34,241,475,255,213 | **62,369,771,210** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 34,241,475,255,213 | 34,241,475,248,162 | **7,051** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 34,241,475,248,162 | 34,241,475,248,096 | **66** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 34,241,475,248,096 | 34,241,474,511,226 | **736,870** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 34,241,474,511,226 | 34,241,474,271,440 | **239,786** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 81D

**6,252,789,569 ≤ τ(81) ≤ 47,826,828,721,925** &emsp; [Initial upper bound of 23,641,262,563,979,038,219,547,765][caps] &emsp; [Lower history](README.md#81d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 23,641,262,563,979,038,219,547,765 | 741,973,577,431,842 | 23,641,262,563,237,064,642,115,923 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 741,973,577,431,842 | 554,542,409,538,863 | 187,431,167,892,979 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 554,542,409,538,863 | 56,934,039,598,159 | 497,608,369,940,704 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 56,934,039,598,159 | 47,837,146,276,863 | 9,096,893,321,296 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 47,837,146,276,863 | 47,829,067,594,553 | **8,078,682,310** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 47,829,067,594,553 | 47,826,839,373,184 | **2,228,221,369** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 47,826,839,373,184 | 47,826,839,365,612 | **7,572** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 47,826,839,365,612 | 47,826,839,352,296 | **13,316** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 47,826,839,352,296 | 47,826,829,496,720 | **9,855,576** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 47,826,829,496,720 | 47,826,828,721,925 | **774,795** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 82D

**6,270,956,424 ≤ τ(82) ≤ 64,793,173,597,336** &emsp; [Initial upper bound of 47,573,001,642,630,528,971,191,465][caps] &emsp; [Lower history](README.md#82d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 47,573,001,642,630,528,971,191,465 | 1,068,264,889,716,158 | 47,573,001,641,562,264,081,475,307 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 1,068,264,889,716,158 | 798,278,350,973,592 | 269,986,538,742,566 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 798,278,350,973,592 | 79,057,284,840,696 | 719,221,066,132,896 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 79,057,284,840,696 | 64,804,865,871,430 | 14,252,418,969,266 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 64,804,865,871,430 | 64,794,651,863,457 | **10,214,007,973** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 64,794,651,863,457 | 64,793,187,662,273 | **1,464,201,184** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 64,793,187,662,273 | 64,793,187,651,776 | **10,497** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 64,793,187,651,776 | 64,793,187,637,087 | **14,689** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 64,793,187,637,087 | 64,793,173,732,458 | **13,904,629** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 64,793,173,732,458 | 64,793,173,597,336 | **135,122** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 83D

**6,279,504,178 ≤ τ(83) ≤ 87,466,858,578,649** &emsp; [Initial upper bound of 95,723,428,274,239,652,953,671,052][caps] &emsp; [Lower history](README.md#83d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 95,723,428,274,239,652,953,671,052 | 1,537,721,003,300,820 | 95,723,428,272,701,931,950,370,232 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 1,537,721,003,300,820 | 1,148,903,321,800,683 | 388,817,681,500,137 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 1,148,903,321,800,683 | 112,273,829,209,753 | 1,036,629,492,590,930 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 112,273,829,209,753 | 87,473,564,463,012 | 24,800,264,746,741 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 87,473,564,463,012 | 87,467,933,588,689 | **5,630,874,323** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 87,467,933,588,689 | 87,466,859,848,065 | **1,073,740,624** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 87,466,859,848,065 | 87,466,859,831,526 | **16,539** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 87,466,859,831,526 | 87,466,859,829,133 | **2,393** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 87,466,859,829,133 | 87,466,858,579,638 | **1,249,495** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 87,466,858,579,638 | 87,466,858,578,649 | **989** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 84D

**6,292,855,461 ≤ τ(84) ≤ 119,498,868,114,331** &emsp; [Initial upper bound of 192,594,777,530,809,024,429,440,652][caps] &emsp; [Lower history](README.md#84d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 192,594,777,530,809,024,429,440,652 | 2,213,025,237,565,736 | 192,594,777,528,595,999,191,874,916 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 2,213,025,237,565,736 | 1,653,195,722,120,373 | 559,829,515,445,363 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 1,653,195,722,120,373 | 156,436,376,039,071 | 1,496,759,346,081,302 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 156,436,376,039,071 | 119,511,470,125,888 | 36,924,905,913,183 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 119,511,470,125,888 | 119,500,747,905,924 | **10,722,219,964** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 119,500,747,905,924 | 119,498,870,109,665 | **1,877,796,259** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 119,498,870,109,665 | 119,498,868,119,115 | **1,990,550** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 119,498,868,119,115 | 119,498,868,114,331 | **4,784** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 85D

**6,300,121,943 ≤ τ(85) ≤ 165,533,799,118,582** &emsp; [Initial upper bound of 387,471,785,661,987,275,910,033,297][caps] &emsp; [Lower history](README.md#85d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 387,471,785,661,987,275,910,033,297 | 3,184,252,463,988,381 | 387,471,785,658,803,023,446,044,916 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 3,184,252,463,988,381 | 2,378,366,332,857,138 | 805,886,131,131,243 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 2,378,366,332,857,138 | 212,168,776,125,903 | 2,166,197,556,731,235 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 212,168,776,125,903 | 165,558,040,629,679 | 46,610,735,496,224 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 165,558,040,629,679 | 165,536,228,270,576 | **21,812,359,103** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 165,536,228,270,576 | 165,533,799,192,909 | **2,429,077,667** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 165,533,799,192,909 | 165,533,799,177,019 | **15,890** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 165,533,799,177,019 | 165,533,799,177,018 | **1** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 165,533,799,177,018 | 165,533,799,118,582 | **58,436** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 86D

**8,033,409,760 ≤ τ(86) ≤ 233,244,617,772,573** &emsp; [Initial upper bound of 779,481,288,583,355,890,554,741,256][caps] &emsp; [Lower history](README.md#86d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 779,481,288,583,355,890,554,741,256 | 4,580,816,900,821,759 | 779,481,288,578,775,073,653,919,497 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 4,580,816,900,821,759 | 3,420,966,935,152,549 | 1,159,849,965,669,210 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 3,420,966,935,152,549 | 286,545,807,393,928 | 3,134,421,127,758,621 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 286,545,807,393,928 | 233,333,161,506,162 | 53,212,645,887,766 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 233,333,161,506,162 | 233,254,970,856,366 | **78,190,649,796** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 233,254,970,856,366 | 233,244,657,776,127 | **10,313,080,239** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 233,244,657,776,127 | 233,244,657,735,789 | **40,338** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 233,244,657,735,789 | 233,244,657,735,777 | **12** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 233,244,657,735,777 | 233,244,620,328,777 | **37,407,000** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 233,244,620,328,777 | 233,244,617,772,573 | **2,556,204** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 87D

**8,186,967,312 ≤ τ(87) ≤ 326,148,499,306,766** &emsp; [Initial upper bound of 1,567,985,453,618,620,717,867,104,480][caps] &emsp; [Lower history](README.md#87d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 1,567,985,453,618,620,717,867,104,480 | 6,588,622,469,678,795 | 1,567,985,453,612,032,095,397,425,685 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 6,588,622,469,678,795 | 4,919,676,597,808,618 | 1,668,945,871,870,177 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 4,919,676,597,808,618 | 386,912,621,717,708 | 4,532,763,976,090,910 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 386,912,621,717,708 | 326,733,249,278,277 | 60,179,372,439,431 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 326,733,249,278,277 | 326,266,650,637,167 | **466,598,641,110** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 326,266,650,637,167 | 326,148,527,737,526 | **118,122,899,641** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 326,148,527,737,526 | 326,148,527,691,082 | **46,444** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 326,148,527,691,082 | 326,148,499,309,814 | **28,381,268** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 326,148,499,309,814 | 326,148,499,306,766 | **3,048** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 88D

**13,448,341,516 ≤ τ(88) ≤ 441,960,815,024,297** &emsp; [Initial upper bound of 3,153,913,350,350,240,236,226,249,931][caps] &emsp; [Lower history](README.md#88d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 3,153,913,350,350,240,236,226,249,931 | 9,474,677,503,653,433 | 3,153,913,350,340,765,558,722,596,498 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 9,474,677,503,653,433 | 7,073,650,810,971,761 | 2,401,026,692,681,672 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 7,073,650,810,971,761 | 524,437,861,760,034 | 6,549,212,949,211,727 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 524,437,861,760,034 | 448,985,879,580,729 | 75,451,982,179,305 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 448,985,879,580,729 | 442,329,888,945,642 | **6,655,990,635,087** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 442,329,888,945,642 | 441,960,861,223,019 | **369,027,722,623** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 441,960,861,223,019 | 441,960,861,214,897 | **8,122** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 441,960,861,214,897 | 441,960,815,058,820 | **46,156,077** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 441,960,815,058,820 | 441,960,815,024,297 | **34,523** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 89D

**15,187,022,354 ≤ τ(89) ≤ 601,597,407,418,662** &emsp; [Initial upper bound of 6,343,508,477,682,148,452,428,233,706][caps] &emsp; [Lower history](README.md#89d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 6,343,508,477,682,148,452,428,233,706 | 13,622,417,424,470,414 | 6,343,508,477,668,526,035,003,763,292 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 13,622,417,424,470,414 | 10,168,849,914,625,565 | 3,453,567,509,844,849 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 10,168,849,914,625,565 | 716,867,095,317,946 | 9,451,982,819,307,619 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 716,867,095,317,946 | 622,923,974,705,339 | 93,943,120,612,607 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 622,923,974,705,339 | 602,661,311,228,189 | **20,262,663,477,150** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 602,661,311,228,189 | 601,597,456,433,449 | **1,063,854,794,740** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 601,597,456,433,449 | 601,597,456,212,839 | **220,610** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 601,597,456,212,839 | 601,597,427,012,275 | **29,200,564** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 601,597,427,012,275 | 601,597,407,418,662 | **19,593,613** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 90D

**22,257,594,908 ≤ τ(90) ≤ 826,133,989,954,386** &emsp; [Initial upper bound of 12,757,981,114,848,159,146,921,992,018][caps] &emsp; [Lower history](README.md#90d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 12,757,981,114,848,159,146,921,992,018 | 19,582,386,437,951,709 | 12,757,981,114,828,576,760,484,040,309 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 19,582,386,437,951,709 | 14,615,811,428,505,939 | 4,966,575,009,445,770 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 14,615,811,428,505,939 | 994,038,717,396,314 | 13,621,772,711,109,625 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 994,038,717,396,314 | 850,500,547,811,701 | 143,538,169,584,613 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 850,500,547,811,701 | 828,567,189,216,862 | **21,933,358,594,839** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 828,567,189,216,862 | 826,134,055,117,888 | **2,433,134,098,974** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 826,134,055,117,888 | 826,134,054,925,794 | **192,094** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 826,134,054,925,794 | 826,134,009,232,537 | **45,693,257** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 826,134,009,232,537 | 826,133,989,954,386 | **19,278,151** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 91D

**25,924,645,212 ≤ τ(91) ≤ 1,159,312,004,632,999** &emsp; [Initial upper bound of 25,657,105,029,653,937,481,666,476,372][caps] &emsp; [Lower history](README.md#91d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 25,657,105,029,653,937,481,666,476,372 | 28,144,946,579,059,077 | 25,657,105,029,625,792,535,087,417,295 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 28,144,946,579,059,077 | 21,003,833,075,358,316 | 7,141,113,503,700,761 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 21,003,833,075,358,316 | 1,410,042,538,682,401 | 19,593,790,536,675,915 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 1,410,042,538,682,401 | 1,183,941,484,995,850 | 226,101,053,686,551 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 1,183,941,484,995,850 | 1,162,241,963,013,606 | **21,699,521,982,244** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 1,162,241,963,013,606 | 1,159,312,020,310,525 | **2,929,942,703,081** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 1,159,312,020,310,525 | 1,159,312,020,112,179 | **198,346** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 1,159,312,020,112,179 | 1,159,312,010,651,568 | **9,460,611** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 1,159,312,010,651,568 | 1,159,312,004,632,999 | **6,018,569** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 92D

**34,514,701,416 ≤ τ(92) ≤ 1,606,750,267,076,411** &emsp; [Initial upper bound of 51,594,950,433,977,612,898,475,436,490][caps] &emsp; [Lower history](README.md#92d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 51,594,950,433,977,612,898,475,436,490 | 40,444,573,477,379,647 | 51,594,950,433,937,168,324,998,056,843 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 40,444,573,477,379,647 | 30,178,685,918,118,944 | 10,265,887,559,260,703 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 30,178,685,918,118,944 | 1,964,645,475,984,769 | 28,214,040,442,134,175 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 1,964,645,475,984,769 | 1,606,771,678,994,076 | 357,873,796,990,693 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 1,606,771,678,994,076 | 1,606,752,717,476,364 | **18,961,517,712** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 1,606,752,717,476,364 | 1,606,750,269,236,043 | **2,448,240,321** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 1,606,750,269,236,043 | 1,606,750,268,653,082 | **582,961** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 1,606,750,268,653,082 | 1,606,750,267,078,869 | **1,574,213** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 1,606,750,267,078,869 | 1,606,750,267,076,411 | **2,458** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 93D

**49,547,941,880 ≤ τ(93) ≤ 2,162,213,599,478,124** &emsp; [Initial upper bound of 103,748,341,393,306,046,572,413,651,523][caps] &emsp; [Lower history](README.md#93d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 103,748,341,393,306,046,572,413,651,523 | 58,109,440,981,591,784 | 103,748,341,393,247,937,131,432,059,739 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 58,109,440,981,591,784 | 43,354,061,387,609,819 | 14,755,379,593,981,965 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 43,354,061,387,609,819 | 2,738,382,228,505,823 | 40,615,679,159,103,996 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 2,738,382,228,505,823 | 2,162,236,507,977,720 | 576,145,720,528,103 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 2,162,236,507,977,720 | 2,162,215,441,054,304 | **21,066,923,416** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 2,162,215,441,054,304 | 2,162,213,619,496,517 | **1,821,557,787** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 2,162,213,619,496,517 | 2,162,213,619,366,907 | **129,610** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 2,162,213,619,366,907 | 2,162,213,599,478,622 | **19,888,285** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 2,162,213,599,478,622 | 2,162,213,599,478,124 | **498** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 94D

**78,452,051,192 ≤ τ(94) ≤ 2,899,670,179,653,557** &emsp; [Initial upper bound of 208,607,581,149,312,761,500,129,286,878][caps] &emsp; [Lower history](README.md#94d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 208,607,581,149,312,761,500,129,286,878 | 83,475,932,552,080,499 | 208,607,581,149,229,285,567,577,206,379 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 83,475,932,552,080,499 | 62,271,374,840,273,113 | 21,204,557,711,807,386 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 62,271,374,840,273,113 | 3,915,453,006,452,804 | 58,355,921,833,820,309 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 3,915,453,006,452,804 | 2,899,676,456,438,364 | 1,015,776,550,014,440 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 2,899,676,456,438,364 | 2,899,670,827,433,828 | **5,629,004,536** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 2,899,670,827,433,828 | 2,899,670,179,818,553 | **647,615,275** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 2,899,670,179,818,553 | 2,899,670,179,749,818 | **68,735** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 2,899,670,179,749,818 | 2,899,670,179,694,923 | **54,895** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 2,899,670,179,694,923 | 2,899,670,179,669,552 | **25,371** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 2,899,670,179,669,552 | 2,899,670,179,653,557 | **15,995** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 95D

**117,106,757,232 ≤ τ(95) ≤ 3,944,814,953,165,814** &emsp; [Initial upper bound of 419,425,183,982,011,600,987,213,075,346][caps] &emsp; [Lower history](README.md#95d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 419,425,183,982,011,600,987,213,075,346 | 119,896,221,159,668,090 | 419,425,183,981,891,704,766,053,407,256 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 119,896,221,159,668,090 | 89,428,878,348,946,115 | 30,467,342,810,721,975 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 89,428,878,348,946,115 | 5,320,817,606,287,946 | 84,108,060,742,658,169 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 5,320,817,606,287,946 | 3,944,898,201,387,178 | 1,375,919,404,900,768 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 3,944,898,201,387,178 | 3,944,821,532,319,628 | **76,669,067,550** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 3,944,821,532,319,628 | 3,944,814,957,022,371 | **6,575,297,257** |
| 2026-12-29 | Alexey Kravatskiy | [2 height layers][layers2] | 3,944,814,957,022,371 | 3,944,814,956,914,294 | **108,077** |
| 2026-12-29 | Alexey Kravatskiy | [16 height layers][layers16] | 3,944,814,956,914,294 | 3,944,814,956,821,118 | **93,176** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 3,944,814,956,821,118 | 3,944,814,953,310,056 | **3,511,062** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 3,944,814,953,310,056 | 3,944,814,953,165,814 | **144,242** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

### 96D

**209,315,424,288 ≤ τ(96) ≤ 5,452,865,595,710,216** &emsp; [Initial upper bound of 843,247,231,924,066,873,042,294,651,806][caps] &emsp; [Lower history](README.md#96d)

| Date | Source or contributor | Method | Previous | Upper | Excluded |
|:--|:--|:--|--:|--:|--:|
| *formula* 1955-07 | R. A. Rankin | [Weighted spherical caps][rankin] | 843,247,231,924,066,873,042,294,651,806 | 172,179,241,008,314,716 | 843,247,231,923,894,693,801,286,337,090 |
| *formula* 1978-09 | Coxeter / Böröczky | [Simplex density bound][simplex] | 172,179,241,008,314,716 | 128,410,102,311,064,685 | 43,769,138,697,250,031 |
| *formula* 1979 | V. I. Levenshtein (via Boyvalenkov et al. v1) | [Universal LP bound][levenshtein] | 128,410,102,311,064,685 | 7,179,212,160,301,016 | 121,230,890,150,763,669 |
| *comparison* 2026-08-29 | Delsarte two-point LP | [Floor certified 26 Dec 2026][twopoint] | 7,179,212,160,301,016 | 5,452,873,172,126,473 | 1,726,338,988,174,543 |
| 2026-12-26 | Alexey Kravatskiy | [Contact bands][56279d4-bands] | 5,452,873,172,126,473 | 5,452,866,716,034,046 | **6,456,092,427** |
| 2026-12-27 | Alexey Kravatskiy | [Two projections][920777b-projected] | 5,452,866,716,034,046 | 5,452,865,596,357,624 | **1,119,676,422** |
| 2026-12-29 | Alexey Kravatskiy | [Refitted height layers][2016adb-layered] | 5,452,865,596,357,624 | 5,452,865,595,861,910 | **495,714** |
| 2026-12-30 | Alexey Kravatskiy | [Nested cap counts][a82fe18-ranked] | 5,452,865,595,861,910 | 5,452,865,595,710,216 | **151,694** |

[By dimension](#by-dimension) &emsp; [Contributors](#spheres-excluded) &emsp; [Sources](#sources)

## Sources

The [source table](upper-literature.csv) records dated reports and project calculations. See [calculation and release notes](UPPER_SOURCES.md) for formulas and Git replay.

* *formula* 1943 [L. Fejes Tóth (via Musin & Tarasov v2), Separation of 14 points][fejes]. Musin and Tarasov, page 3 and refs. 13–14. The maximum minimum angle for 14 points is below 58.681°, hence below 60°.
* 1953 [Schütte & van der Waerden, Exclusion of 13 points][schutte-van-der-waerden-1953]. Das Problem der dreizehn Kugeln. Together with the icosahedral arrangement this settles 3D.
* *formula* 1955-07 [R. A. Rankin, Weighted spherical caps][rankin]. Theorem 2, equation (14). Section 4 prints the floors for 5–8D.
* 1978-09 [Coxeter / Böröczky, Simplex density bound][boroczky-1978]. Coxeter proposed the bound in 1963. Leech and Sloane printed values in Table I (1971). The date here is Böröczky’s proof.
* *formula* 1978-09 [Coxeter / Böröczky, Simplex density bound][simplex]. Equation (2) evaluated in the higher dimensions. See the [volume calculation](UPPER_SOURCES.md#simplex-density).
* 1979 [Odlyzko & Sloane, Linear programming][odlyzko-sloane-1979]. Table I. Includes extra constraints in 17D. See also the independent proofs for 8D and 24D.
* *formula* 1979 [V. I. Levenshtein (via Boyvalenkov et al. v1), Universal LP bound][levenshtein]. Theorem 2 at s = 1/2. The exact cases in 8D and 24D have joint credit.
* 1979 [Levenshtein and Odlyzko & Sloane (via Boyvalenkov et al. v1), Independent linear programming proofs][exact]. Both proofs give equality with E₈ and the Leech lattice. Each dimension appears once.
* 1993-08 [Boyvalenkov & Dodunekov, Refined LP polynomials][boyvalenkov-dodunekov]. Some new bounds on the kissing numbers, table for dimensions 25–32. The last column compares Levenshtein’s bound.
* 1994 [P. G. Boyvalenkov, Further LP restrictions][boyvalenkov-1994]. Small improvements of the upper bounds of the kissing numbers in dimensions 19, 21 and 23, Atti Sem. Mat. Fis. Univ. Modena 42 (1994), 159–163. Each drops one sphere.
* *documented* 1999 [Conway & Sloane via Pfender v2, Two-point LP][pfender-lp]. Pfender, Table 1, attributes the comparison to the third edition of Sphere Packings, Lattices and Groups. The edition carries a 1999 copyright.
* 2002 [Vsemirnov & Rzhevskii, Exclusion of 380 points][vsemirnov-rzhevskii-2002]. An upper bound for the contact number in dimension 9.
* 2003-09-26 [O. R. Musin v1, Extended LP method][musin-2003]. Preprint in 2003. The Annals of Mathematics proof appeared in 2008.
* 2005-01-27 [F. Pfender v1, Additional inequalities][pfender-2005]. Table 1. The preprint predates the 2007 journal article.
* 2006-08-16 [Bachoc & Vallentin v1, Three-point SDP][bachoc-vallentin-2008]. Semidefinite programming (SDP) using triples of code points. Preprint in 2006, journal article in 2008.
* 2009-02-06 [Mittelmann & Vallentin v1, SDP of degree 12][mittelmann-vallentin-2009-v1]. First preprint, Table 1.
* 2009-05-04 [Mittelmann & Vallentin v2, SDP through degree 14][mittelmann-vallentin-2009]. Second preprint, Table 1.
* 2016-09-16 [Machado & de Oliveira Filho v1, High-precision SDP][machado-oliveira-2018]. Preprint in 2016, journal article in 2018.
* 2022-02-24 [Leijenhorst & de Laat v1, Clustered low-rank SDP][leijenhorst-de-laat-2022]. Table for 11–23D, using the reported SDP floors. The journal article appeared in 2024.
* 2024-04-29 [de Laat, Leijenhorst & de Muinck Keizer v1, Four-point SDP][de-laat-leijenhorst-de-muinck-keizer-2024]. The 6D upper bound drops by one.
* *documented* 2026-08-26 [Leijenhorst & de Laat, Cohn table, ref. 10][august]. Attribution per the archived 25–48D table. The cited paper tabulates results through 23D.
* *documented* 2026-08-26 [H. Cohn (table), Archived 72D row][august72]. The archived integer equals the independently checked two-point LP floor.
* *comparison* 2026-08-29 [Delsarte two-point LP, Floor certified 26 Dec 2026][twopoint]. This project used the [integer floors over all degrees](../upper_bounds/BANDS.md#sharp-integer-comparison-for-the-two-point-lp) retrospectively for the 29 August cutoff. Cohn’s table already covered 72D.
* 2026-10-29 [Alexey Kravatskiy, Conditional cap inequality][cap72]. Reported in October and cited in the December release. The project withdrew its claim of literature priority. The comparison uses the independently verified LP floor.
* 2026-12-04 [K. Hashimoto, Rational SDD-SOS certificates][hashimoto-2026-spherical-codes]. Tables 3 and 4.
* 2026-12-14 [Qiyuan Gu, Retained SDP terms][gu1]. First version. The next version retains all three integers.
* 2026-12-14 [Qiyuan Gu, Extended SDP results][gu2]. Second version. Three additional dimensions. The 15 December paper reports the same six bounds.
* 2026-12-29 [Alexey Kravatskiy, 2 height layers][layers2]. December 27 coefficients. Two height layers improve 29 bounds.
* 2026-12-29 [Alexey Kravatskiy, 16 height layers][layers16]. The same coefficients with sixteen layers improve 14 of those bounds again.

[1062b11-bisectors]: https://github.com/alexlegeartis/KissingNumbers/commit/1062b1127e9b40c4aa026bae298661bb6e13fb91
[1c50ed2-neighbors]: https://github.com/alexlegeartis/KissingNumbers/commit/1c50ed22c4793b03df49020c7115eaac16ab45e1
[2016adb-layered]: https://github.com/alexlegeartis/KissingNumbers/commit/2016adbf2bcc9b41e8dbdbe6cf6d3e2417c32103
[2eb9210-neighbors]: https://github.com/alexlegeartis/KissingNumbers/commit/2eb9210df39a1eb3d527ccf7a7d5602f811103bc
[38fbf12-bisectors]: https://github.com/alexlegeartis/KissingNumbers/commit/38fbf12fec40bc712fbe7537d1ca7e852456240f
[3c89889-bisectors]: https://github.com/alexlegeartis/KissingNumbers/commit/3c8988989cc0774d3a83b874940e9fde81ad949e
[4c8060c-legacy]: https://github.com/alexlegeartis/KissingNumbers/commit/4c8060c8737968ce3086cbf60f8629fe529aedc2
[56279d4-bands]: https://github.com/alexlegeartis/KissingNumbers/commit/56279d4b7e69eabeda31fdbcec4bfa017452a9be
[56279d4-edges]: https://github.com/alexlegeartis/KissingNumbers/commit/56279d4b7e69eabeda31fdbcec4bfa017452a9be
[642144d-refined]: https://github.com/alexlegeartis/KissingNumbers/commit/642144dcda4b994bd82d5cfb41c4651397e73a6e
[920777b-projected]: https://github.com/alexlegeartis/KissingNumbers/commit/920777bec7fc341cd4c8e95486ba46356c91a21b
[9a57e30-legacy]: https://github.com/alexlegeartis/KissingNumbers/commit/9a57e30599e05fd9de2f8ebcccc20bdb23c82bbd
[a122e8f-legacy]: https://github.com/alexlegeartis/KissingNumbers/commit/a122e8f908327298260004860d03dac68a5907d0
[a82fe18-ranked]: https://github.com/alexlegeartis/KissingNumbers/commit/a82fe18c3e82c482485c02ea62c1858d8ce4cc99
[a82fe18-reused]: https://github.com/alexlegeartis/KissingNumbers/commit/a82fe18c3e82c482485c02ea62c1858d8ce4cc99
[august]: https://github.com/alexlegeartis/KissingNumbers/blob/75a4047263135c4b4a84b9dd58c4bbbbf03177bd/verifications/closed/dim32-44-ers-audit/data/cohn_kissing.html#L439-L605
[august72]: https://github.com/alexlegeartis/KissingNumbers/blob/75a4047263135c4b4a84b9dd58c4bbbbf03177bd/verifications/closed/dim32-44-ers-audit/data/cohn_kissing.html#L606-L612
[bachoc-vallentin-2008]: https://arxiv.org/abs/math/0608426v1
[boroczky-1978]: https://doi.org/10.1007/BF01902361
[boyvalenkov-1994]: https://math.bas.bg/wp-content/uploads/2021/01/Boyvalenkov-publications.pdf
[boyvalenkov-dodunekov]: https://www.researchgate.net/publication/270274593_Some_new_bounds_on_the_kissing_numbers
[c87dc5a-legacy]: https://github.com/alexlegeartis/KissingNumbers/commit/c87dc5a79c731e966d4587faedc03c36b8422fab
[c885d9a-legacy]: https://github.com/alexlegeartis/KissingNumbers/commit/c885d9ace64c0c74985eec224bea6a31f3dd2d2f
[cai12d23]: https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/blob/0e97e8c44d26b696c5512935a75c58962ef75d76/README.md
[cai16d24]: https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/blob/f4217b2dffd62902dd63384ef15d2b4e033d650b/README.md
[cai16d25]: https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/blob/a59ccd2f6c3641336dbe846395ae264be3ca5b91/README.md
[cai17d24]: https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/blob/550c9b412ad7d583e8a23fb70f6c19677f3de5e0/README.md
[cai17d25]: https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/blob/5a4d431c9a48925a7ed6627f6715459f6e702107/README.md
[cai18d25]: https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/blob/37d9e5e0f24accbd16a8c9fc115e4af9b15dbe8f/README.md
[cai19d25]: https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/blob/04f163a0db97f115d509cc054aa6af3528bf7a3f/README.md
[cap72]: UPPER_SOURCES.md#october-72d-bound
[caps]: UPPER_SOURCES.md#caps
[d25fe7b-legacy]: https://github.com/alexlegeartis/KissingNumbers/commit/d25fe7b7db4f14b952f51755eeb5bd345bcd44d2
[d8cac52-legacy]: https://github.com/alexlegeartis/KissingNumbers/commit/d8cac5216df9114c57b650f5dde6931104c9411a
[dc07048-bisectors]: https://github.com/alexlegeartis/KissingNumbers/commit/dc07048b96a14d78940304b17975f2358f6a748b
[de-laat-leijenhorst-de-muinck-keizer-2024]: https://arxiv.org/abs/2404.18794v1
[dec17]: https://github.com/calistra-labs/calistra-math-proofs/blob/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds/december-17/bounds.tsv
[elementary]: UPPER_SOURCES.md#elementary
[exact]: https://arxiv.org/pdf/1507.03631v1#page=5
[fejes]: https://arxiv.org/pdf/1410.2536v2#page=3
[gu1]: https://doi.org/10.5281/zenodo.25199928
[gu2]: https://doi.org/10.5281/zenodo.25202749
[hashimoto-2026-spherical-codes]: https://github.com/ramuza0113-sketch/kissing-spherical-lean4
[initial]: https://github.com/calistra-labs/calistra-math-proofs/blob/27d4beef47cc59a830c546b7035c412a6ad0578f/README.md
[layers16]: ../upper_bounds/LAYERS.md#fixed-coefficients
[layers2]: ../upper_bounds/LAYERS.md#fixed-coefficients
[leijenhorst-de-laat-2022]: https://arxiv.org/abs/2202.12077v1
[levenshtein]: https://arxiv.org/pdf/1507.03631v1#page=5
[machado-oliveira-2018]: https://arxiv.org/abs/1609.05167v1
[mittelmann-vallentin-2009]: https://arxiv.org/abs/0902.1105v2
[mittelmann-vallentin-2009-v1]: https://arxiv.org/abs/0902.1105v1
[musin-2003]: https://arxiv.org/abs/math/0309430v1
[nyam-osor-2026]: https://doi.org/10.5281/zenodo.24187437
[nyam-osor-2026-b]: https://doi.org/10.5281/zenodo.24215730
[nyam-osor-2026-c]: https://doi.org/10.5281/zenodo.24218556
[odlyzko-sloane-1979]: https://doi.org/10.1016/0097-3165(79)90074-8
[pfender-2005]: https://arxiv.org/abs/math/0501493v1
[pfender-lp]: https://arxiv.org/pdf/math/0501493v2#page=12
[rankin]: https://doi.org/10.1017/S2040618500033219
[schutte-van-der-waerden-1953]: https://doi.org/10.1007/BF01343127
[simplex]: https://www.math.bas.bg/serdica/2012/2012-507-522.pdf#page=4
[tomar-2026-kissing]: https://doi.org/10.5281/zenodo.23638109
[tomar-2026-kissing-b]: https://doi.org/10.5281/zenodo.23992400
[tomar-2026-kissing-c]: https://doi.org/10.5281/zenodo.24093811
[twopoint]: https://github.com/alexlegeartis/KissingNumbers/blob/56279d4b7e69eabeda31fdbcec4bfa017452a9be/upper_bounds/bounds_9_96.csv
[vsemirnov-rzhevskii-2002]: https://doi.org/10.1070/RM2002v057n05ABEH000559
[wave1]: https://github.com/calistra-labs/calistra-math-proofs/blob/80eb0e19026efb154e103d5dd8c4595838fcb38c/README.md
[wave2]: https://github.com/calistra-labs/calistra-math-proofs/blob/2d887fa1f7da1c2ea5a1dc6e822ba5130be12c04/README.md
[wave3]: https://github.com/calistra-labs/calistra-math-proofs/blob/7148a089e372e1b147ec0ec87a68704b7d54a85d/README.md
[wave4]: https://github.com/calistra-labs/calistra-math-proofs/blob/d33462927e7e129571ccc55b8575e32f7f919385/README.md
[wave4b]: https://github.com/calistra-labs/calistra-math-proofs/blob/81edfc84dfdf82e794148a087cc53072f03b4689/README.md
[wave5]: https://github.com/calistra-labs/calistra-math-proofs/blob/81edfc84dfdf82e794148a087cc53072f03b4689/README.md
