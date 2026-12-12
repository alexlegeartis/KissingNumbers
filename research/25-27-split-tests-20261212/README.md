# Splitting Leech points in dimensions 25–27

**No change to the record counts.** The new 25D construction has 197,595 points and a third distinct equator. The 26D and 27D searches did not beat 201,236 and 210,108. Those are [Takhanov's counts](https://github.com/k-nic/KissingNumbers), as listed in the [12 December comparison](../../common/cohn_20261212.json).

| Dimension | Constructive search | Certified restriction |
|---:|---|---|
| 25 | One more exchange of split centres, with 1,837,545 independent local parameters after a deformation | All 194,618 possible radial splits outside the triple endpoints fail even if all 971 triples rotate independently |
| 26 | Searched the 1,386 retained sites in three exceptional frames | A bound on the mean projection of two replacements at the other 63,488 retained mixed sites |
| 27 | Searched the 1,216 retained sites in the same three frames | The same bound at the other 55,296 retained mixed sites |

The restrictions concern particular replacements. They give no general upper bound on the kissing number. See the [25D circle proof](RADIAL.md) and [26D and 27D second moment proof](MIXED.md) for the precise hypotheses.

## The new 25D tie

Use squared norm 32. The [previous exchange](../25-27-centres-and-frames-20261212/) restored centre 32 and split the image of centre 24 under a sign change. We found a second possible replacement for 32. In the 990-centre graph, only two unused centres have exactly two neighbours among the original 59. The other one touches 22 and 32. After returning 32 to the equator, we placed two points over this new site, then optimized all 2,913 angles and 123 other points. The resulting [exact certificate](exchange25.json) has 194,559 equatorial points, 971 triples, 59 pairs and five additional points.

We also tried keeping two of the three competing centres, and searched for different 60-centre sets by changing several sites at once. Scoring connected triples of adjacent centres in isolation produced eight new candidate sets whose triples passed the local numerical screen. Every complete set still had conflicts. A local fit does not test the interaction through the shared circles and the other added points.

**Distinguishing the equators.** Write E for the retained equator and take h to be the negative of its vector sum. The following three invariants distinguish all three examples.

| Split replacing centre 32 | Squared length of h | Largest product with h in E | Number attaining it |
|---|---:|---:|---:|
| Original centre 32 | 95,664 | 1,144 | 3 |
| Sign change of centre 24 | 95,696 | 1,144 | 3 |
| New centre | 95,664 | 1,144 | 2 |

The full shell has second moment matrix 262,080 times the identity. Any different hyperplane misses at least 262,080/32 = 8,190 shell points. Even after adjoining the 3,036 other points it cannot contain as many as E. Thus the original equator is intrinsic in each of the three configurations before deformation.

## Releasing 76,320 points simultaneously

[flexibility.py](flexibility.py) certifies a margin of 1/2,500 for every pair involving one of the 123 free points and for the circle pairs that require testing. For distinct circles in one class the centre product is at most 4 and the radius squared is 12. For a circle against the equator, its projection is a convex combination of two deleted endpoints. These two automatic bounds persist under changes to the circle angles.

There are 76,320 retained shell points that are common neighbours of **no** pair of endpoints of a circle. Call these the exposed points. Every circle point has tail magnitude greater than 2⁻¹¹. Its smaller endpoint weight is (1 − |cos θ|)/2 ≥ sin² θ/4. Each exposed point has product at most 8 with at least one endpoint, against the general limit of 16. The resulting gap is at least 2 sin² θ, greater than 2⁻²⁵.

Color the exposed points greedily in lexicographic order, making two points adjacent at product 16. The checker uses 526 colors numbered from zero. For color c take the signed height fraction

    s = (−1)^c 2^(−34 − 2 floor(c/2)).

Replace the equatorial point x by (√(1−s²) x, √32 s). The motion is less than 2|s| in unit coordinates. It changes a product with any stationary point by less than 64|s| in the original scale. This preserves the gaps against the circles and free points. Products below 16 between shell points start at most 8, so they also stay below 16.

At an old shell contact with fractions s and t (zero for a fixed point), the new product is bounded by

    16 √((1−s²)(1−t²)) + 32 st ≤ 16 − 8(s²+t²) + 32 st.

If one point moved, this is strictly less than 16. For equal signs the smaller magnitude is at most one quarter of the larger, since their colors differ. With M the larger magnitude, the gap is at least M²/2. This calculation deals with the conflicts between tilted neighbours that arise if all points are moved by the same amount.

Thus all 76,320 moved points can now vary independently on the full sphere. The 123 other free points and the 2,913 angles can vary simultaneously. A common chord radius of 2⁻¹¹²⁴ in unit coordinates suffices, since the smallest nonzero |s| is 2⁻⁵⁵⁸ and changing two unit vectors by this radius changes their product by at most twice the radius. The explicit radius is very small. The result concerns local freedom and supplies no room estimate for a whole extra point.

This gives **24 × (76,320 + 123) + 2,913 = 1,837,545 real parameters**. The remaining 118,239 shell points contain 24 independent fixed vectors. There are finitely many possible images of this fixed tuple in any other configuration, with at most two orthogonal maps per image. Passing to isometry classes therefore loses no continuous parameters.

## Replay

Run from the repository root with Python and NumPy, using assertions. For the 26D part put [coordinates26_201236.npz](https://github.com/k-nic/KissingNumbers/blob/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates/dim26/coordinates26_201236.npz) in the inputs directory. The checked-in [27D coordinates](../dim27_discrete_20261121/data/d27_coordinates.npz) and both switch families are loaded by the [previous checker](../25-27-centres-and-frames-20261212/frames.py). The two 25D proof scripts also run separately without external inputs.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=research/25-27-split-tests-20261212
inputs=/path/to/inputs
python -B "$dir/replay.py" "$inputs" --check
python -B verifications/improved/dim25-critical-cluster/source/verify_general.py \
    "$dir/exchange25.json" --output /tmp/independent25.json
```

[verification.json](verification.json) records the deterministic results. The independent checker prints a historical baseline of 197,584. The present comparison is 197,595.

To rerun the numerical exchange, install SciPy and also supply [the version 0.3 exact.json](https://github.com/k-nic/KissingNumbers/blob/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates/dim25/exact.json). Use a new output file. Roundoff and optimizer choices can change the rational coordinates.

```sh
python -B "$dir/search.py" "$inputs/exact.json" /tmp/new-centre.json
python -B verifications/improved/dim25-critical-cluster/source/verify_general.py \
    /tmp/new-centre.json --output /tmp/new-centre-check.json
```

The optional flags `--extra original` and `--extra mate` try to reach 197,596 by keeping an additional split. These are experimental searches. A low numerical loss is insufficient for acceptance.
