# Equal-size kissing configurations in dimensions 26 and 27

The files generate 262,144 labeled configurations in each dimension. All have 201,212 points in dimension 26 or 210,108 in dimension 27, matching Takhanov's benchmarks. Inner-product counts distinguish at least 9,805 orthogonal congruence classes in dimension 26 and 8,385 in dimension 27. In dimension 27 at least 84 pairwise noncongruent examples are fully antipodal. Each gives 105,054 real projective lines of coherence at most 1/2.

## The construction

Use squared radius 128 and maximum pairwise inner product 64. The starting 27-dimensional coordinates come from the Leech midpoint construction. Equal-cardinality exchanges between it, the two repository variants, and isometric images give a 210,108-point intermediate configuration with 196 points lacking antipodes. The published 27-dimensional coordinates have 180 such points.

Take the 196 unpaired points of the intermediate configuration as vertices of a graph. Join two vertices when their inner product is less than −64. Its nine components have sizes 16 (once), 20 (three times), and 24 (five times). In each component of size m the coordinate files exhibit an independent subset of size m/2. Keep that subset and insert its m/2 antipodes. Within this replacement the old signs satisfy the original kissing inequality. The new cross-sign products satisfy it by independence. Points in different components can use either choice because there is no conflict edge between the components. All 196 points can therefore be paired simultaneously while preserving the original cardinality.

For the 26-dimensional base, intersect the antipodal 27-dimensional configuration with the hyperplane where the middle tail coordinate is zero (coordinate 25, zero-based). Drop that coordinate and restore all compatible equatorial Leech roots. Of the resulting 201,172 points, 200,864 have a nonzero component in the 16-dimensional complement of the chosen octad. Keep these 200,864 points. Replace the remaining 308 with the 348-point kernel from Takhanov v0.2. The nine switch components lie in the slicing hyperplane and have nonzero projection to that 16-dimensional complement. Their two states still have the same size, and the exact checker tests every interaction with the new kernel.

Each component can be set independently to its original unpaired state or to its paired state. Consequently the 27-dimensional number of unpaired points takes the values

\[
16a+20b+24c,\qquad 0\leq a\leq1,\quad 0\leq b\leq3,\quad 0\leq c\leq5.
\]

In dimension 26 add 104, from the fixed rational kernel. There are 38 distinct values in either case. An orthogonal change of coordinates preserves antipodality, so different values distinguish noncongruent configurations. Several choices with the same value may also be noncongruent.

## Four states per component

Write U for the original unpaired rows of one component and A for the half selected above. The data verify all four choices independently. They are the signed pairs from A, the signed pairs from its complement in U, U itself, and −U. Thus the original two-state family is embedded in a four-state family with 4⁹ = 262,144 labeled members. Pairing every component gives 2⁹ = 512 labeled choices. The fixed rational kernel in dimension 26 still has 104 unpaired points.

To distinguish configurations, form the histogram of the floors of squared-radius-128 inner products over all unordered pairs, then the same histogram over pairs of points without antipodes. Both histograms and the number of unpaired points are orthogonal invariants. The script uses a fixed integer linear functional of each histogram. Terms from pairs of fixed points contribute the same constant throughout the family and can be dropped. Summing the contributions within and between switch components avoids rebuilding each Gram matrix. All comparisons use exact dot products or exact integer division. Distinct resulting triples certify noncongruence. Among the 512 choices with every switch paired, this test distinguishes 81 in dimension 26 and 84 in dimension 27.

The four-state generator reads its code as nine base-four digits, least significant digit first. Digits 0 and 1 choose the antipodal states. For example, code 87381 has all nine digits equal to 1.

```sh
python four_states.py --dimension 27 --verify --code 87381 --output alternate27.npz
python four_states.py --dimension 26 --verify
OPENBLAS_NUM_THREADS=2 python distance_counts.py
```

## Independent continuous motions in dimension 26

Eighty of the 104 rational rows in the base can move simultaneously, each with its own parameter. For each of these rows x the script finds a vector w with exactly two entries equal to ±8. It verifies x·w = 0 and ∥w∥² = ∥x∥² = 128. Replace x by

```text
((1 − t²) x + 2t w) / (1 + t²),       |t| ≤ 1/16384.
```

For pairs containing one moving row, the verifier bounds the resulting quadratic inequality over the entire interval with integer arithmetic. For pairs of moving rows, the original inner-product slack is at least 512/16384 and the verifier checks that moving both rows can change their inner product by at most this amount. All choices of the 80 parameters are therefore compatible. The fixed integral rows span dimension 26. An orthogonal map into any given target configuration is determined by the images of 26 fixed, linearly independent rows, so each congruence class occurs for only finitely many parameter choices. This gives continuously many pairwise noncongruent examples at 201,212 points. Run `python continuous26.py` to verify the family.

## Verification and coordinate format

All verification scripts use Python 3 and NumPy. Run them from the extracted directory.

```sh
OPENBLAS_NUM_THREADS=1 python verify_points.py
OPENBLAS_NUM_THREADS=1 python verify_switches.py
```

The first command verifies every norm and all 20,243,033,866 pairs in the 26-dimensional base and all 22,072,580,778 pairs in the 27-dimensional base. Binary32 matrix multiplication represents the integral dot products exactly because the sum of absolute products is at most 128. Rational dot products are checked by integer cross-multiplication. The second command checks the two states of every component, all four choices across each pair of components, the interactions with every fixed row, and the antipodality invariant. Together these checks certify all 1,024 labeled configurations.

In each NPZ file, concatenate the array `integer` with `numerators / denominators[:,None]` to get coordinates in the radius-√128 normalization. Preserve the integer numerator and denominator arrays for exact arithmetic. Divide by √128 to obtain unit vectors. For example, generate and verify the 27-dimensional configuration with all nine components in their unpaired state with

```sh
python verify_switches.py --dimension 27 --mask 511 --output choice27.npz
OPENBLAS_NUM_THREADS=1 python verify_points.py choice27.npz
```

Mask 0 places all nine switches in their paired state. All data needed for verification are included.

The 26-dimensional base has 104 unpaired rational points. A separate selection of 48 of them and their antipodes gives a fully antipodal 201,204-point configuration, or 100,602 real projective lines of coherence at most 1/2. Its integer part is the one in `base26.npz`. To generate and verify this optional configuration, run

```sh
python projective26.py lines26.npz
OPENBLAS_NUM_THREADS=1 python verify_points.py lines26.npz
```

## Source coordinates

- R. Takhanov, *Lower bounds for kissing numbers between dimensions 25 and 31*, [pinned coordinate repository](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441). Version 1 supplies the 27-dimensional source, and version 0.2 supplies the 26-dimensional kernel.
- The [27-dimensional midpoint and head-frame variants](https://github.com/alexlegeartis/KissingNumbers/tree/33a2d073fab587433f3d0a6f906d0576ee236ef4/research/dim27_discrete_20261121) provide further starting coordinates.
