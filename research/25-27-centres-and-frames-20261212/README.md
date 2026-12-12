# Changing split centres and frames in dimensions 25–27

All three point counts **tie Takhanov**. No registered lower bound changes. The [verification results](verification.json) cover the following constructions.

| Dimension | Points | New result |
|---:|---:|---|
| 25 | 197,595 | A different retained Leech shell, provably noncongruent to the source |
| 26 | 201,236 | At least 2⁸⁶ isometry classes in one family with 44 independent choices |
| 27 | 210,108 | At least 2²⁰⁴ isometry classes in one family with 96 independent choices |

For **every member** of the 26D and 27D families, adding a single point whose first 24 coordinates lie anywhere on a segment joining two Leech minimal vectors is impossible. The tail can be any real vector of the required length. This leaves coordinated replacements, deformations, and other projections open.

## Inputs and replay

The 25D construction is self-contained. To compare it to its parent or rerun the search, use [Takhanov’s version 0.3 exact.json](https://github.com/k-nic/KissingNumbers/blob/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates/dim25/exact.json). Put it and the [26D version 0.3 coordinates](https://github.com/k-nic/KissingNumbers/blob/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates/dim26/coordinates26_201236.npz) in one directory. The [27D source](../dim27_discrete_20261121/data/d27_coordinates.npz) is already in this repository and comes from [version 0.1](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). The loaders check the published inputs by SHA-256.

Run from the repository root with Python and NumPy. The chord test compiles the earlier [C++17 interval checker](../26-30-midpoint-obstruction-20261212/boxes.cpp). The large matrix products run faster with CuPy on CUDA. Omit `--cuda` for CPU execution.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=research/25-27-centres-and-frames-20261212
inputs=/path/to/inputs
python -B "$dir/centres.py" --source "$inputs/exact.json"
python -B "$dir/frames.py" 26 --data "$inputs" --cuda --index 0 --export /tmp/member26.npz
python -B "$dir/frames.py" 27 --cuda --index 0 --export /tmp/member27.npz
python -B "$dir/chords.py" --data "$inputs" --cuda
```

The two family checks verify all combinations regardless of the index requested for export. Indices run from zero to one less than the corresponding `configurations` value in the receipt. The first group is the least significant digit. In 26D normalize each exported `integer_rays` row separately to length √128 before adjoining it to `fixed_integer`. The 27D export consists of `points` of squared norm 128.

## Dimension 25

The [earlier search](../25-31-mixed-search-20261212/) found a candidate for a 60th split by changing signs on the support of the third shift in centre 24. It touches centres 32 and 46, in zero-based source order. The new construction restores centre 32 to the equator and splits the candidate instead. We optimized all 2,913 circle angles and all 123 remaining points together.

The [certificate](data/centres25.json) retains 194,559 equatorial points. Removing 1,942 endpoints and 59 additional centres from 196,560, then adding 971 triples, 59 pairs and five further points gives 197,595. [centres.py](centres.py) uses the [existing exact arithmetic](../../verifications/improved/dim25-critical-cluster/source/verify_general.py) and the [elementary shell bound](../../verifications/improved/dim25-critical-cluster/PROOF.md). Each circle projects onto a segment with both endpoints removed. The product bound is automatic against the remaining shell. For distinct circles of the same class it follows from the centre product bound 4 and the squared radius 12. Outward integer enclosures give a margin of at least 1/2500 on all other pairs involving an added point.

This margin lets each circle point move independently along its own circle and each of the 123 other points move independently on the sphere, up to chord distance 1/32768 from its certified position. The product changes by at most 2√32/32768. This gives 5,865 free real parameters. Another 76,320 retained shell points touch no circle. The checker counts them through common neighbours of the two endpoints, since all circle feet are strictly interior. A search tilting some of these points also had to enforce the angles between tilted neighbours. It did not yield a verified 60th split.

**Distinguishing the two configurations.** In both cases the equator is the unique linear hyperplane containing 194,559 points. The full shell has second moment matrix 262,080 times the identity in its span. Any other hyperplane therefore misses at least 262,080/32 = 8,190 shell points. Even all 3,036 added points cannot make up the difference. An isometry must preserve the squared norm of the sum of the equatorial points. That invariant changes from 95,664 to 95,696.

To repeat the numerical exchange with SciPy, choose a fresh output path and run the independent checker on it. L-BFGS uses only near pairs at each step. The final acceptance test covers all pairs. Numerical runs can produce different rational coordinates.

```sh
python -B "$dir/search25.py" "$inputs/exact.json" /tmp/new25.json
python -B verifications/improved/dim25-critical-cluster/source/verify_general.py \
    /tmp/new25.json --output /tmp/new25-check.json
```

The older checker prints a historical comparison to 197,584. The current comparison is 197,595. The experimental `--keep-all` mode of the search keeps centre 32 split too and targets 197,596. It failed to clear the conflicts in this run.

## Dimensions 26 and 27

Use the octad I = {0, 2, 4, 5, 6, 10, 11, 23}, its complement J in the first 24 coordinates, and the final two or three coordinates T. For a fixed head p of squared norm 64 in one body block, take orthogonal heads u, v of squared norm 64 in the other block. Remove the four points with heads p and ±u or ±v. Use the four new heads (±u ± v)/2 with the same p. Give the two sign patterns of equal signs one tail line and the two of opposite signs the perpendicular line on that coordinate pair. Taking both signs on each line gives eight points. The search varied the axes, the pairing with the two lines and which body block was fixed. Each choice paid for its actual missing roots.

* In 26D the 16 fixed octad heads have between 7 and 18 compatible choices each. The construction combines them with 28 binary choices from the [previous family](../26-30-switch-families-20261212/). There are 200,776 common directions.
* In 27D one starting exchange replaces 128 lifts supported on I and T and 64 mixed equatorial points by 64 restored pure octad roots and 128 lifts with squared block norms (64, 32, 32). This opens a second frame for these lifts. We varied 64 complementary heads and 32 octad heads jointly. We built a conflict graph on 2,160 eight-point choices, split it into two components on 48 groups each, and searched for mutually compatible lists maximizing the product of their sizes. The retained 604 choices give 32 groups of size 2, four of size 3, 20 of size 4, eight of size 8 and 32 of size 12. There are 208,956 common directions.

The [26D](data/class26.npz) and [27D](data/class27.npz) archives encode the families relative to the pinned inputs, with source rays last. Remove `drop`, append `add`, then choose one option from each group. Consecutive `choice` offsets delimit the groups of options. Consecutive `rows` offsets delimit each option in `points`, including all equatorial points restored by that choice.

[frames.py](frames.py) checks norms, cardinalities, every common pair, all option-to-common pairs, and all option pairs that can coexist. Binary32 accumulates integral products exactly because the sum of absolute products is at most 128. Products involving long integer rays are checked in integer arithmetic before normalization. Distinct options give different point sets, since different groups cannot share a point.

**Counting up to isometry.** In 26D the [ray invariant](../26-30-switch-families-20261212/families.py) identifies 26 linearly independent permanent directions by intersections of unique unordered pairs. Thus an isometry between members must be the identity.

In 27D every choice in a given group has the same second moment. The full second moment has distinct eigenvalues 1,050,624 on I, 1,101,312 on J and 289,280 on T. Consequently an isometry preserves each of these subspaces. The 1,452 points with nonzero tail and a zero body block are common and form an invariant set. Starting with their three squared block lengths, refine colours by the multiset of products to each colour. An isometry fixing an already selected list preserves the resulting classes. Fixing another point costs at most the size of its class by orbit-stabilizer. Refinement after each selection gives successive factors 2, 4, 2, 2, 16, 2, 2, 2, 2. At this stage the individually fixed points span 27 dimensions, certified by reduction modulo 1,009. Each isometry class therefore accounts for at most 8,192 members.

## The extra-point search

[chords.py](chords.py) uses the [contact-segment and noncontact tests](../26-30-switch-families-20261212/README.md) with multiway choices. For a contact midpoint m the tail has squared length 32. For each existing tail y the integral rows impose an upper bound on its product with the new tail. Within a group take the **maximum** of these upper bounds over the mutually exclusive choices for each y. These relaxed bounds are necessary for every member, even if different options attain the maxima. The exact interval test excludes all remaining cases.

| Dimension | Potential endpoints | Contact midpoints | Excluded by common integers | By common rays | By choices |
|---:|---:|---:|---:|---:|---:|
| 26 | 4,762 | 411,980 | 410,629 | 443 | 908 |
| 27 | 13,632 | 3,107,712 | 3,103,232 | 0 | 4,480 |

For each open half of a contact segment the checker uses opposite-tail witnesses or a sum of rays, enumerating choices relevant at the nearer endpoint. For noncontact pairs it checks the shell product spectrum and the interval bounds from the poles and axial frames. For a group with more than two options it checks that every option retains the nearer endpoint or supplies an incident lift aligned with each possible sign pattern. The binary checker handles the remaining endpoints while ignoring all larger groups. The exclusion concerns one insertion with all existing directions fixed. It gives no general upper bound on the kissing number.
