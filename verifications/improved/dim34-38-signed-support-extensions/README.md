# Signed support extensions in dimensions 34, 35, 37 and 38

The largest change is in 38D. Extending a 36-dimensional projective code
by two coordinates gives **695,800 points**, up **10,156** from the previous
repository construction. All four entries are constructive lower bounds.
The search leaves optimality open.

| Dimension | Dense | Full octads | Half octads | Star points | Roots | Total | Previous | Gain |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 34 | 147,456 | 1,981 × 128 | 13 × 64 | 592 | 1,836 | **404,284** | 404,280 | **4** |
| 35 | 180,224 | 2,138 × 128 | 0 | 784 | 1,796 | **456,468** | 456,460 | **8** |
| 37 | 262,144 | 2,622 × 128 | 9 × 64 | 544 | 2,228 | **601,108** | 599,636 | **1,472** |
| 38 | 327,680 | 2,849 × 128 | 9 × 64 | 384 | 2,488 | **695,800** | 685,644 | **10,156** |

Run both commands here with Python 3.10+ and the standard library.

```sh
python verify.py
python check_sources.py
```

The first command reconstructs the counts and checks every type of pair
by integer arithmetic. It uses the [shared geometric checks](../dim35-37-octad-rebuild/verify.py).
The second independently recounts the support changes from [sources.json](sources.json).
Neither command needs a solver or network access.

## Extending the projective code

Start with [Brouwer’s 2,742 octads](https://aeb.win.tue.nl/codes/cwc/d8/a36.8.8.2742H)
on three projective lines of size 12. The [orbit generator](../dim37-38-qr-merge/supports37.py)
reconstructs the binary code. Append one or two initially unused coordinates.
The permutation at index *i* gives the source axis assigned to target axis *i*.
Keep an octad if the sum of absolute entries over its axes is at most eight
for every dense row.

| Dimension | Kept initially | Removed | Inserted | Final full octads | Uses of each added axis |
|---:|---:|---:|---:|---:|---|
| 37 | 2,406 | 45 | 261 | 2,622 | 232 |
| 38 | 2,338 | 58 | 569 | 2,849 | 325 and 328 |

The first 32 axes form four blocks of eight. Each dense row outside the
main binary code vanishes on one block and uses a pair of tail coordinates
with absolute entry two. In 37D the pairs were reassigned. The missing
edges on the five tail coordinates are now {33, 34} and {35, 36}.
In 38D the dense layer stays unchanged. For the first round in 38D we
sampled candidates containing both added axes and kept the full candidate
lists using at most one. Repeated exchanges exposed further choices.

On axes 16–23 and 33–36 in 37D, and 0–7 and 32–35 in 38D, we selected
nine half octads using parity checks. The [12-axis construction](../dim37-qr-flat-repack/)
provided a starting pattern. In 38D the final search selected the signs,
the mobile full octads and the stars jointly. Compared with the previous
38D result, 79 extra full octads give 10,112 points and one extra half
octad gives 64. Five fewer reciprocal pairs cost 20 points.

## Exchanges in 34D and 35D

Starting from the [34D certificate](../dim33-38-joint-sign-exchanges/)
and [35D certificate](../dim35-37-octad-rebuild/), preserve the dense rows
and every half octad. Index full octads by their five-subsets. Walk among
equal-size packings and collect the octads that occur in them. Group these
choices into sets whose members all conflict with one another. When the
number of groups equals the number of mobile octads, preserving the count
requires one choice per group. An integer program used this constraint to
optimize the octads and stars together.

The 34D solution replaces 26 full octads and gains one reciprocal pair.
The 35D solution replaces 50 full octads and gains two reciprocal pairs.
If the centre of one star is a leaf of the other in both directions,
the two incidences remove just one set of four roots. This accounts for
each four-point gain.

## Second search

The [first version](https://github.com/alexlegeartis/KissingNumbers/tree/c6cfb1ebf82103817e7bca361462e238772bc8bb/verifications/improved/dim34-38-signed-support-extensions)
used 2,619 full octads in 37D and 2,847 in 38D. We fixed the half octads
and indexed full octads by their five-subsets. For each eligible replacement
we tracked how many selected octads it intersected in at least five axes.
To move between packings we inserted an octad with two conflicts, removed
both neighbours and tried further exchanges among the newly available
choices. We rolled back an attempt if it failed to recover the starting
count. Rebuilding the index after a gain opened further replacements.
We then optimized the stars together with the mobile octads.

| Dimension | Change in full octads | Change in reciprocal pairs | Points added |
|---:|---:|---:|---:|
| 35 | 0 | +1 | 4 |
| 37 | +3 | −1 | 380 |
| 38 | +2 | −2 | 248 |

## Exact geometry

Bit zero represents axis zero. Every point has squared norm 32. The maximum
allowed product is 16. Divide the points by √32 for unit vectors.

* Each entry in `dense` consists of a signed row and binary generators.
  Flip signs on the XOR of any subset of the generators. The verifier
  checks independence and minimum weight within each bank, then computes
  every possible projected sign difference between banks.
* A `full` mask gives the 128 even signings of eight entries of magnitude
  two. A `half` row `[h, p, a, q, b]` gives a support and two independent
  checks. The negative mask must have overlap parities *a* and *b* with
  *p* and *q*. The verifier expands all 64 choices. Five-subset occupancy
  excludes a large intersection with any full octad. All pairs of half
  points are tested directly.
* Each row of `stars` gives a centre of magnitude four with either sign,
  followed by four leaves of magnitude two with even sign parity. The
  verifier bounds absolute products between distinct stars and across
  layers. Within one star the sign rule ensures the required separation.
* For every unordered pair of axes except a centre and one of its leaves,
  add the four choices of signs on two entries of magnitude four. Any
  surviving root meets a star with product at most 16. Distinct roots and
  all remaining cross products obey the same bound.

## Sources

The [previous 34D and 38D data](../dim33-38-joint-sign-exchanges/) and
[35D and 37D data](../dim35-37-octad-rebuild/) include the dense codes from
[S. Ma’s witnesses](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing#dimensions-covered-by-cohn)
and the earlier sparse constructions based on Qihong Lin’s support codes.
Those packages document the input hashes and attribution, including H. Park,
C. Kremer and Calistra Labs, and D. Shan. The support changes, parity checks
and tail reassignment above describe the modifications. See the notices for
[Lin](../dim35-37-octad-rebuild/Lin33-LICENSE.txt),
[Ma](../dim35-37-octad-rebuild/Ma-LICENSE.txt),
[Calistra](../dim35-37-octad-rebuild/Calistra-LICENSE.txt) and
[Shan](../../../research/signed-support-barriers-20261225/Shan-LICENSE.txt).
