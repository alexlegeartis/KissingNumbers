# Layer rebuilds in dimensions 25 through 35

The searches on 22 November produced exact exclusions for three specified constructions. The 27D witness remains at Takhanov's 210,108, and the 35D repository construction remains at 415,360.

## Contracting the two-point Leech fibres

Write the Leech coordinates as the reference octad and its sixteen-coordinate complement. In the squared-norm-128 convention, there are 61,440 fibres of the form `(a,w), (-a,w)` with squared projection norms 32 and 96. Each of the following replacements has squared norm 128. Inside each replacement the largest product of distinct points is 64. Here `t` is a unit vector on the added coordinates.

- A triangle consists of `(0, (2√2/3)w, (8√6/3)t)` and the two points `(±a, (2√2/3)w, -(4√6/3)t)`.
- A rectangle consists of the four points `(±a, (√6/3)w, ±4√2 t)` with the two signs independent.

Each point clears every equatorial Leech root outside its own fibre. In fact, testing an exterior root `(b,v)` against both original signs gives `|a·b| + w·v ≤ 64`. When `w·v ≥ 0`, the contraction only decreases that bound. When `w·v < 0`, use `|a·b| ≤ 64` directly. This leaves at most two equatorial deletions per fibre.

For the 210,108-point [27D witness](../dim27_discrete_20261121/data/d27_midpoint_switch.npz), take all 26 signed tails obtained by normalizing the nonzero vectors of `{0,±1}³`. An integer enclosure of the square roots certifies that each of the **11,182,080 labelled candidates** conflicts with at least six of the existing 26,796 points with nonzero tail. The count is over generation labels. This rules out inserting any member of either catalogue with up to five removals outside the equator. It leaves open joint exchanges that share more deletions. [Exact replay](verify_leech_fibres.py) · [Reference construction](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1)

The corresponding exploratory screens used axes and diagonals in 26D and axes in 28D–31D. They returned no contracted candidate with at most five blockers among the screened additions to the original Leech shell. In 25D the triangle's two smaller-height points sometimes had few blockers. The third point always exceeded the four-blocker cutoff in the screened configuration.

## Projecting the Coxeter–Todd construction to 35D

Start with the [502,821-point 36D code](../../verifications/improved/dim36-ct-nonlocal/). Project orthogonally along a shortest vector of one of its three Coxeter–Todd blocks or along a shortest vector of that block's dual lattice. Normalize the projected points individually. The exact upper bounds below apply to every subset of source points that survives each specified projection.

| Projection normal | First block | Second block | Third block |
| --- | ---: | ---: | ---: |
| Shortest lattice vector | 408,684 | 408,900 | 408,693 |
| Shortest dual vector | 398,946 | 398,388 | 398,928 |

The Gram determinant is 729. The source similarity matrix `M` satisfies `M G Mᵀ = 3G`, and `M G` is divisible by three. Thus the row lattice of `M/3` is contained in the dual and has its covolume. Applying `M/3` to the 756 shortest lattice vectors gives the complete shortest dual shell.

The check enumerates 378 lines of each type in each block, for **2,268 directions**. If the normal has squared length `p/q` and the two integer altitudes are `a` and `b`, the projected product times `p` is `p(x·y) − qab`. The projected squared lengths times `p` are `12p − qa²` and `12p − qb²`. A positive product exceeds the kissing threshold exactly when four times its square exceeds the product of these squared lengths. Matching disjoint violating pairs within each coset while fixing both other blocks gives a lower bound on the number of required deletions. Every matching edge and disjointness are checked. The bounds credit all 2,268 source axial points. [Exact replay](verify_ct_projection.py)

## Folding two octad coordinates into one

Take the published 2,742-octad packing on 36 ordinary coordinates. Merge a marked pair and keep magnitude two on all ordinary sites. Octads containing neither mark are ordinary octads. Those containing one mark have seven ordinary sites and magnitude two on the merged axis. Those containing both marks have six ordinary sites and magnitude `2√2` on the merged axis. Allow arbitrary subsets of the respective sign families, with one body parity for each signed axis value.

For a fixed sign on the merged axis, a pair of seven-site supports that meet in four places cannot both select the signed points matching on those places. The same holds for a six-site support meeting both in three places. If the six-site support differs from the symmetric difference of the two seven-site supports, a random common sign assignment conditioned on the three body parities projects uniformly to each family's sign choices. Indeed, the other two parity equations have independent restrictions to the coordinates outside each support. The expected number of selected points among these three pairwise conflicting points is at most one. The two seven-site families have 64 points each per axis sign, and the six-site family has 32. A matched triple therefore retains at most 64 points per sign. A matched pair of seven-site families has the same bound by conditioning on its two parities.

Disjoint pairs and triples give an upper bound of **408,268** for every one of the 630 coordinate folds, even with all 131,072 dense points and all roots credited. The fold bound permits individual sign deletions within the indicated families. [Exact replay](verify_octad_fold.py) · [Source octads](../../verifications/improved/dim37-38-qr-merge/supports37.py)

## Other finite searches

- **25D.** The second-shell census screened all 16,773,120 Leech vectors of squared length 48 at both signed heights. The finite optimization found zero gain among the candidates with at most 16 incumbent blockers, after evaluating their mutual conflicts. The same outcome held in the tested weighted root averages and sampled circle banks. The standalone second-shell lift and its 280-per-side ceiling are known. [Cohn–Jiao–Kumar–Torquato](https://arxiv.org/abs/1102.5060)
- **27D.** A separate census averaged two omitted equatorial roots with product below 64, using smaller weights of `1/2`, `1/3` and `1/4`. The tail restores squared norm 128 and ranges over the same 26 directions as in the fibre check. Every candidate with at most three non-equatorial blockers was already in the witness. The 960 surviving generation labels represented 224 distinct points.
- **33D–35D.** With Lin's 1,713 octads fixed on the first 32 coordinates, there are 48,709 six-coordinate supports that meet every fixed octad in at most four places. Each support assigned to a tail line gives 64 points via one body parity and two tail signs. The same tail line can use a given body triple at most once. In 33D this gives at most 248 assignments, so these layers, the dense code, and the roots total at most 368,320. Three tail lines separated by 60 degrees in 34D gave 267 assignments and a 369,408-point configuration. The six signed two-coordinate lines in 35D gave 476 assignments and 383,180 points. Both are counts from feasible assignments. Searches with fewer body coordinates and larger Coxeter root palettes, including 63 lines of `E7`, also fell short. [Lin's baseline](https://arxiv.org/abs/2611.03682)

Replay from the repository root with Python, NumPy 2 and SciPy installed.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python research/25_35_layer_rebuild_20261122/verify_leech_fibres.py --workers 16
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python research/25_35_layer_rebuild_20261122/verify_ct_projection.py --workers 16
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python research/25_35_layer_rebuild_20261122/verify_octad_fold.py
```
