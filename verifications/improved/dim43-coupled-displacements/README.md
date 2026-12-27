# A 43-dimensional kissing configuration with 2,947,230 points

Starting with the [438 affine families](../dim43-45-rebuilt-sections/) we gain **4,017 points**. All rays are normalized individually. The construction permits different points of a single family to move in different directions.

| Operation | Change | Running total |
|---|---:|---:|
| Parent configuration | | 2,943,213 |
| Remove 495 points of squared body length 12 and 542 of length 10 | −1,037 | 2,942,176 |
| Insert ten families of 495 points | +4,950 | 2,947,126 |
| Insert individual points of squared body length 10 | +104 | **2,947,230** |

## Reproduce the result

Run the following from this directory with assertions enabled, NumPy and a C++17 compiler supporting OpenMP and signed 128-bit integers. Allow several GB of RAM. The first command verifies the parent counts and angles independently. The second uses those facts and checks the new configuration.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B ../dim43-45-rebuilt-sections/verify43.py --workers 8
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --workers 8
```

The second command accepts `--cache DIRECTORY` to reuse enumerations and `--save DIRECTORY` to export the certificate. Use a dedicated cache for this construction. The file `removed.npy` lists the family index and 40 body coordinates of each deletion. The rows of `adjusted.npy` give the final 43 integer coordinates for the movable families in the order below. All other retained rays are specified by their original data.

## The exchange

Use the positive definite matrix G and the 438 family records from [heads43.npz](../dim43-45-rebuilt-sections/heads43.npz). The body x is an integer row of length 40 in a prescribed residue class modulo 3 with xGxᵀ = 3r. For a triple h and D = 300,000,000, take the integer ray (Dx, h) with metric M = diag(G, 3I₃).

The search found nine compatible residue classes by scanning possible head triples on the length-12 layer. All 4,455 candidate points in those classes had conflicts with the original directions. The largest cosine was about 0.500498 against the families chosen to move. The same old point could be needed by multiple candidates, and moving it could create a conflict with another old point. We therefore solved for all corrections together. A tenth class uses a second head on a body shell already in the parent. Its conflicts overlap the deletions from the first nine classes.

* [additions.txt](additions.txt) gives the ten residue strings and integer head triples. Each row contributes 495 distinct vectors with r = 12.
* [refill.txt](refill.txt) gives 104 individual rows (x, h) with r = 10. This last step replaces 53 old points for a further gain of 51.
* Sort the parent rows stably by decreasing r. Move to the front, preserving the order in both parts, the rows with |Σhᵢ| equal to 109,035,000 or 412,725,000. These first 99 rows have 36 × 9,180 + 27 × 495 + 684 = 344,529 points. Sort the bodies within each movable row lexicographically. Family indices start at zero.

For every new point, remove all conflicting fixed parent points. Keep every point in the 99 movable families. The numerical search works in tangent spaces of the unit sphere. It starts with linear projections, then corrects for the quadratic terms in the normalized products, repeatedly scanning for newly active constraints. The last step rounds the corrections to integer coordinates. The proof checks the resulting integers, so varying the floating-point proposals cannot make an invalid result pass.

In the reference run, 344,523 of the 344,529 rows had nonzero integer corrections. Six rows kept their initial coordinates. The largest displacement between unit vectors was about 0.001882. The verifier checks the 1/500 limit on every row, including those with zero correction.

## Exact checks

[verify.py](verify.py) pins the input archive and uses the [shell recovery routine](../dim41-45-tilted-exchanges/verify.py) to list bodies. It tests norms, residues, distinctness and the required counts. For the ten new families it suffices to exhibit 495 bodies apiece. Completeness of the parent shells follows from the preceding proof.

For two anchors (Dx,h) and (Dy,k) put N = rD² + h·h, P = sD² + k·k and u = xGyᵀ/3. Their normalized product is

    (D²u + h·k) / √(NP).

The chord between each adjusted unit vector and its original direction is at most 1/500. With m moving endpoints a product can increase by at most m/500, by the triangle inequality and Cauchy–Schwarz. The verifier computes the largest safe integer u using

    2(D²u + h·k) ≤ (1 − 2m/500) √(NP).

For two distinct parent points the same inequality with m = 0 already holds. The residues c and d determine u ≡ cGdᵀ/3 mod 3 since both residue rows annihilate G modulo 3. If the largest allowed parent value in this congruence class is safe, the whole pair of families is settled.

[replay.cpp](replay.cpp) scans the remaining pairs of bodies, including all pairs involving a new point. It excludes the diagonal and uses the exact integer cutoff above. For two fixed endpoints, exceeding it requires a deletion or, if both are new, rejection. For a retained pair with at least one moving endpoint, every product exceeding the cutoff is checked after displacement.

Write [a,b] = aMbᵀ and Q(a) = [a,a]. For a moving ray a with new integer coordinates b, the displacement test is

    2·500² [a,b] ≥ (2·500² − 1) √(Q(a) Q(b)).

The verifier checks positivity and squares both sides in arbitrary precision. For each of the 36,055,008 close pairs of retained rays b and c with at least one movable endpoint, the last check requires

    2[b,c] ≤ ⌊√Q(b)⌋ ⌊√Q(c)⌋.

This conservative test implies the required cosine bound of 1/2. For the initial products both 40-coordinate operands have entries bounded by 1,000, so 32-bit sums suffice. The final ray entries are below 10¹² in absolute value and their metric forms below 10¹⁵. The signed 128-bit comparison holds at most 43 terms of size less than 10²⁷ on the left before doubling. The separation inequality also rules out duplicate unit vectors.
