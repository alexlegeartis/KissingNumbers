# Row contact midpoints in 27 dimensions

Work in Takhanov's integral normalization with squared norm 128 and off-diagonal inner products at most 64. Use the octad and complement from the upstream 27D certificate. Its 69,120 shell points with squared projections (64,64) split into 2,160 rows of 32 points. A row has a fixed octad projection h and complement projections forming the sixteen antipodal pairs of an orthogonal frame. A row contact joins two points r,s on different frame axes. The candidate is ((r+s)/2,t), with two entries of t equal to ±4 and its remaining entry zero. The only possible equatorial conflicts are r and s. Every other shell vector satisfies both endpoint inequalities, hence their average. The published witness uses 128 such midpoints and pays 64 additional equatorial deletions.

## All individual signed choices with the remaining added layers fixed

Erase the 128 row midpoints and restore their 64 equatorial deletions. The baseline has 210,044 points. Independently enumerate the 480 contacts in each row and test all twelve tails against the other 26,668 added points. Of the 1,036,800 edges, 672 admit a tail. They give 2,688 individually admissible signed points, confined to 16 heads. Their tails all lie in the same coordinate plane. At each of these heads the eligible endpoints comprise both signs on six or eight mutually orthogonal complement axes. All are present in the baseline.

Take one such head, with m axes available. The old 2m points on those axes and every new point at this head have the same head h, with h·h = 64. Subtract h. The remaining nonzero vectors have equal norms and pairwise nonpositive inner products in dimension m+2. There are at most 2(m+2) of them. One proof normalizes them and uses their Gram matrix G: every off-diagonal entry u satisfies u² ≤ −u, and the sum of all entries is nonnegative. Thus tr(G²) ≤ 2N, while the rank bound gives tr(G²) ≥ N²/(m+2). The possible net gain at one head is at most four. The 16 heads therefore contribute at most 64 in total. Takhanov attains this bound. This proof permits different tail signs to be selected individually.

## Complete eight-point replacements with other original guards released

Keep the 25,088 fibre midpoints. Allow every other added point from the published witness, apart from the row midpoints being rebuilt, to be removed individually, with corresponding Leech shell points restored whenever permitted. A complete replacement chooses two complement axes in one row. The four choices of their signs specify four contact edges. Each pair of opposite edges receives both signs of one D3 tail line, and the other pair receives both signs of the perpendicular line.

The 1,036,800-edge census against the fibre midpoints admits 16,352 edges. Enumerating all complete eight-point replacements in that list yields 816 options on 40 heads. Each option pays four shell points beyond the fibre deletions and adds eight. On any one head two different options conflict. On 16 heads a complete option clears all the other original added points. On each of the other 24 heads every option requires the same eight deletions for that head.

There are 640 additional shell points that could be recovered by removing original guards, beyond the 64 already restored when the old row layer was erased. Charge one unit for each recovery and four for each newly used head among the 24 guarded heads. These 736 demands have an explicit matching to distinct original guards. Each matched guard must be deleted if its demand is realized. The verifier constructs that matching and checks every edge. Thus recovered roots and guarded heads cannot increase the net count beyond the four points per unguarded head. The published witness again attains 210,108. This second statement concerns complete eight-point replacements and allows the auxiliary and pure midpoint layers to change by deletion.

Run from this directory with the pinned version 0.1 certificate directory as the argument.

```sh
OPENBLAS_NUM_THREADS=1 python verify_rows.py /path/to/KissingNumbers/version1/certificates
```

The computation uses Python 3, NumPy and a C++17 compiler. The separate `verify_octad.py` checks that the 112 original points supported on the reference octad are the only allowable points anywhere in that real eight-dimensional subspace when the exterior stays fixed. Its input is `version1/certificates/data/d27_coordinates.npz`.

[Upstream coordinates and source conventions](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version1/certificates)
