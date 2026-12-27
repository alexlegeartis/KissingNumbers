# Two saturated 36D configurations and three-block extensions to 40D

The four-block construction has **533,592 points** in dimension 36. It falls 4,544 short of the [538,136-point octad construction](../../verifications/improved/dim35-37-octad-rebuild/). The three-block construction has **508,194 points**, a gain of **1,548** over the [506,646-point Coxeter–Todd rotation](../../verifications/improved/dim36-ct-rotation-exchange/). Both 36D configurations are saturated in their respective lattice shells. Any improvement in the same shell must move or remove existing points.

These are research witnesses. The repository lower bounds are unchanged.

| Dimension | Four E8 blocks | Three K12 blocks | Repository bound on 27 December 2026 |
| ---: | ---: | ---: | ---: |
| 36 | 533,592 | 508,194 | 538,136 |
| 37 | | 511,866 | 601,356 |
| 38 | | 518,766 | 710,652 |
| 39 | | 527,588 | 951,700 |
| 40 | | 541,932 | 1,355,696 |

## Reproduce the results

Run from this directory using Python 3.10+ and NumPy. The first two commands check all configurations. The last two also prove saturation in 36D. The last command includes the restricted maximum proof, which can be run separately with `--maximum`.

```sh
python verify_e8.py
python verify_ct.py
python saturation.py
python verify_ct.py --saturation
```

For an independent check of every coordinate pair in all six codes, use a fresh output directory and a C++17 compiler. OpenMP is optional.

```sh
python verify_e8.py --export points
python verify_ct.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs points
```

| File | Unordered pairs | Maximum inner product | Pairs at maximum |
| --- | ---: | ---: | ---: |
| `d36.bin` | 142,359,944,436 | 16 | 790,655,392 |
| `ct36.bin` | 129,130,316,721 | 6 | 782,747,874 |
| `ct37.bin` | 131,003,145,045 | 6 | 784,506,456 |
| `ct38.bin` | 134,558,821,995 | 6 | 787,938,000 |
| `ct39.bin` | 139,174,285,078 | 6 | 792,066,975 |
| `ct40.bin` | 146,844,875,346 | 6 | 798,811,566 |

For each extension, the checker verifies that the first 508,194 rows equal the 36D code padded with zeros. It reuses the pair counts for this prefix and computes every product involving at least one new row.

Each binary file contains consecutive rows of signed bytes with one byte per dimension and no header. The E8 file uses Euclidean coordinates of squared norm 32. The `ctD.bin` files use squared norm 12 in the orthogonal sum of three copies of `gram12.txt` and, for D above 36, `tailD.txt`. To obtain Euclidean unit vectors from a row in basis coordinates, multiply it on the right by a lower triangular Cholesky factor of the Gram matrix, then divide by the square root of the squared norm.

## Four E8 blocks and three frames in D4

Start with the 428,480-point [packet section](../../verifications/improved/dim33-35-e8-packets/) in four copies of the doubled E8 lattice. The four remaining coordinates lie in twice D4, so all four entries are even and their sum is divisible by four. Use the twelve lines of the vectors with two entries of magnitude two and two zeros. For `0 <= j < i < 4` in increasing order of `(i,j)`, put 2 at `j` and then 2 or −2 at `i`. Each line uses both signs.

| Part | Count |
| --- | ---: |
| Section at zero tail | 428,480 |
| 808 packets in [d36.json](d36.json), each with eight words, eight lifts and two signs | 103,424 |
| Two poles per line | 24 |
| Three frames with eight tails, four positions and sixteen lifts | 1,536 |
| Two partial packets with four words each, eight lifts and two signs | 128 |
| Total | **533,592** |

The frames use all 24 tails of squared norm 16. The first frame consists of the eight signed coordinate vectors of length four. The second and third consist of sign choices for `(2,2,2,2)` with even and odd numbers of minus signs, respectively. For frame `i` numbered from one, put heavy label `16i` in any one E8 position and zero in the others. Each fixed tail now has a full orthoplex of 64 bodies in 32 dimensions.

The last eight words use the perpendicular tails `(2,0,0,2)` and `(0,2,2,0)`. Their two half-turn pairs on each line are explicit in [verify_e8.py](verify_e8.py). The check takes the largest product between any two local lift sets and adds these four maxima and the actual tail product. Within a product, any change of lift costs at least 16 from the diagonal.

### Coverage of the shell

[Saturation](saturation.py) tests all 6,343,811,544 lattice points of squared norm 32 by factoring the shell. The [section routines](../../verifications/improved/dim32-34-e8-tournaments/saturation.py) handle zero tail and rule out any local vector of squared norm above 16 using the axial points. The poles cover tails of squared norms 24 and 32. The three frames cover tails of squared norm 16.

At squared tail norm 8 the body has either three roots or one heavy block and one root. The section leaves 162,274 three-root words and the preliminary two-block test leaves 480 mixed pairs. The check expands each surviving heavy label into its 16 individual vectors. For each fixed incoming vector the blocker can choose a maximizing lift in each block independently. Every candidate has a blocker with product strictly above 16. Inverting the tail preserves the configuration, so checking one sign on each line suffices.

## Three Coxeter–Todd blocks

The [earlier certificate](../../verifications/improved/dim36-37-ct-cell-rebuild/) supplies only the local Gram matrix, a similarity and the coordinate pairing. [verify_ct.py](verify_ct.py) enumerates the local vectors by exact rational arithmetic. A label in the six-dimensional ternary quotient is written as an integer from 0 to 728 with least significant trit first. Matrices act on rows. The kernel has minimum squared norm 12 by the similarity. Write `w` for the minimum squared norm of a class and `d(a,b) = w(a−b)` for the distance on labels.

| Minimum | Labels | Minimal lifts per label |
| ---: | ---: | ---: |
| 0 | 1 | 1 |
| 4 | 252 | 3 |
| 6 | 224 | 18 |
| 8 | 252 | 81 |

Take the 756 minimal kernel vectors on each of the three axes of blocks. For every label `x` of weight 4 or 6 take `(xR,x,0)` and its cyclic rotations, with all independent minimal lifts. This gives `3×756 + 756×243 + 672×324 = 403,704` points.

Use four triples of weight-four labels as seeds.

| Seed | Orbit size |
| --- | ---: |
| (1, 6, 6) | 270 |
| (1, 113, 561) | 2,160 |
| (3, 110, 223) | 720 |
| (27, 35, 638) | 720 |

Close each seed under cyclic rotation and the two matrices `GENERATORS` acting simultaneously on all labels. The matrices preserve the quotient distances and commute with `R`. This gives 3,870 triples and 104,490 lifts. The direct check verifies every pair of quotient rows, independently of the symmetry argument. Inside any one row a change of lift has squared length at least 12 by the kernel minimum.

### Exact maximum with the base and symmetries fixed

A triple `(a,b,c)` of weight-four labels must satisfy `d(a,bR) = 8` and the two cyclic tests. Against `(xR,x,0)` the second coordinate can agree only at `x=b`. Otherwise all three differences have weight at least four. These tests are therefore sufficient. They are necessary even for an individual lift by the sharp local products checked in the saturation proof.

The tests leave 729,000 triples. They split into 346 orbits, of which 24 meet the distance test internally. To compare two orbits, one representative of the first against the whole second suffices by transitivity. The same test applies within each orbit after skipping the representative itself. The verifier finds a maximum weight clique by branching on the largest included index. The maximum is 3,870 triples for unions of these orbits over this fixed base. Changing the base, dropping symmetry or taking partial products leaves this optimization problem.

### Saturation without assuming symmetry of the incoming point

The 36D product shell has 573,860,700 points of squared norm 12. The possible local norms up to order are `(12,0,0)`, `(8,4,0)`, `(6,6,0)` and `(4,4,4)`. The axial test enumerates 139,860 local vectors, each with a blocker of product 9 or 12. Every weight-eight lift can be matched exactly, with a nonnegative contribution elsewhere. A weight-six lift can also be matched exactly on the required support and the other contributes at least two.

For an incoming weight-four lift and any blocking label of weight four or eight, the best product equals half the sum of weights minus half their quotient distance. The verifier checks this for every label pair by minimizing the best product over the incoming lifts. Consequently a violation in the quotient blocks every lift. Each of the 346 candidate orbits has a representative blocked by the selected triples. Invariance of the selected triples extends this to the entire orbit.

### Dimensions 37 through 40

Append both signs of tails of squared norm four on the lines of A1, A2, D3 or D4. Each body has two weight-four labels and a zero. For each cyclic placement the parameters in `D_LINES` or `A_LINES` select affine maps `y = sign(h) xR + X[abs(h)]` on trits. Filter against the section and earlier lines, resolve shared-label conflicts within the line, then add the listed exceptions. The verifier checks the final distances from scratch. The pure tails have squared norm 12.

| Dimension | Lines | Selected bodies counted once per line | Points per body | Pure tails |
| ---: | ---: | ---: | ---: | ---: |
| 37 | 1 | 204 | 18 | 0 |
| 38 | 3 | 587 | 18 | 6 |
| 39 | 6 | 1,077 | 18 | 8 |
| 40 | 12 | 1,873 | 18 | 24 |
