# Searching dimensions 25 through 31 together

The strict improvement is [251,600 in 31D](../../verifications/improved/dim31-mixed-heads/), up 64 from the repository entry in the [12 December Cohn snapshot](../../common/cohn_20261212.json). The 28D repository result already exceeds [Takhanov’s 223,496](../../verifications/improved/dim28-takhanov-root-exchange/) by 32. The searches below did not beat his 25D, 26D, 27D, 29D or 30D counts.

A subsequent [frame exchange search](../../verifications/improved/dim29-30-frame-exchanges/) beats Takhanov in 29D and 30D by 123 and 36. It changes the underlying frames before the local search.

The later [quaternary construction](../../verifications/improved/dim28-31-quaternary-frames/) raises 28D to **224,656** and 31D to **251,942**. The table below describes the earlier search inputs.

## One family in six dimensions

For each configuration we tested the same 240 octad projections and 4,320 complementary projections with every signed tail of the specified form. The last column counts individual insertions compatible with every original row, including the 26D rays.

| Dimension | Fixed configuration | Candidates | Compatible |
|---:|---:|---:|---:|
| 26 | 201,236 | 4,147,200 | 0 |
| 27 | 210,108 | 6,220,800 | 0 |
| 28 | 223,528 | 24,883,200 | 0 |
| 29 | 232,392 | 93,312,000 | 0 |
| 30 | 249,300 | 261,273,600 | 0 |
| 31 | 251,536 | 595,123,200 | 108 |

The exact fixed-configuration enumeration rules out just this type of direct insertion in 26D–30D. The 31D calculation admits eight simultaneous additions. The [final exchange](../../verifications/improved/dim31-mixed-heads/data/exchange.npz) gains another 56 by changing other layers too.

The 27D, 28D and 31D inputs live in the repository. Use the [pinned Takhanov certificates](https://github.com/k-nic/KissingNumbers/tree/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates) for 26D, 29D and 30D. Put the three NPZ files in one directory and use its path for `--inputs`. The [existing loader](../26-30-midpoint-obstruction-20261212/verify.py) checks their hashes. Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 python verifications/improved/dim31-mixed-heads/scan.py --inputs /path/to/inputs 26 27 28 29 30 31
```

## A possible 60th split in 25D

Takhanov’s [25D certificate](https://github.com/k-nic/KissingNumbers/blob/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates/dim25/exact.json) uses three circle classes and 59 additional split centres. In the squared-norm-32 model, all 59 centres have products (8, 0, 0) with the three class shifts. Among the 4,730 shell vectors with this profile outside the circle endpoints, 990 have product at most 8 with every midpoint of classes two and three. These are search filters. There may be useful centres outside the filters.

Connect two of the 990 centres when their product is 16. Each has degree 100. Changing the signs on the support of the third shift pairs up 58 of the 59 selected centres. Applying the same change to the remaining one gives a candidate adjacent to centres 32 and 46 in zero-based certificate order. Including it raises the induced edge count from 26 to 28. A numerical search moving split points and circle angles together still left conflicts. The sign pairing concerns the centres alone and gives no new kissing bound.

To reproduce the graph and recover the extra centre, run the following command on the pinned input.

```sh
python research/25-31-mixed-search-20261212/centres25.py /path/to/exact.json
```
