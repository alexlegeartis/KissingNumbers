# Local integer-ray exchanges in Takhanov’s 27-dimensional construction

Take Takhanov’s 210,108-point integral certificate at commit `77f0860bf93a745140e6e25481d3f60773b11441`, file `version1/certificates/data/d27_coordinates.npz`. The coordinate hash is pinned in `verify.py`.

Let \(K\) be the subspace on the eight octad coordinates \(0,2,4,5,6,10,11,23\) and the last three coordinates. Exactly 476 incumbent points lie in \(K\). Keep the 209,632 points outside \(K\). Allow new unit directions \(z/\|z\|\) in the displayed eleven-coordinate system, where \(z\) is integral and \(1\leq \|z\|^2\leq32\). This family contains all 476 old directions as well as directions whose normalized coordinates are irrational.

Every exchange deleting at most twelve old points and inserting at least one genuinely new direction from this family loses at least two points. The empty exchange retains the 210,108-point construction.

The scanner visits every one of the 387,071,038 nonzero numerator vectors, using antipodality to evaluate one side of the first-coordinate split. Divide each incumbent or exterior projection by two and write \(h\) for the resulting integer row. The threshold is \(h\cdot z\leq \lfloor\sqrt{8\|z\|^2}\rfloor\), since the full incumbent norm after division is \(\sqrt{32}\). Exterior projections of squared norm at most 8 satisfy this by Cauchy–Schwarz. For the others the program checks the inequality directly. Distinct signs are restored and positive integer multiples of each ray are identified.

A blocker is a kernel point violating that inequality. Group the distinct new directions according to their exact blocker set. An integer Gram-matrix check verifies that no two directions from any one such group may coexist. For a union \(U\) of blocker sets, the number of admitted groups is therefore an upper bound on the number of insertions. Every connected union of up to the designated number of blockers is enumerated by repeatedly adjoining a group that intersects the current union. Disjoint connected components of a proposed trade have additive deletion costs. Removing old points beyond the needed blockers can only reduce the surplus.

| Maximum deletions | New directions with affordable blockers | Distinct blocker sets | Connected unions examined | Largest upper bound on surplus with a new direction |
|---:|---:|---:|---:|---:|
| 8 | 4,752 | 4,424 | 8,306 | −2 |
| 10 | 16,256 | 15,672 | 87,626 | −2 |
| 11 | 29,944 | 28,976 | 297,510 | −2 |
| 12 | 48,344 | 45,960 | 1,112,651 | −2 |

Reproduce with Python, NumPy, and a C++17 compiler. The `--budget` option selects one row of the table. The calculation uses integer comparisons throughout. The C++ shell scan uses portable code or AVX-512BW according to the host compiler’s target.

```sh
python verify.py /path/to/version1/certificates/data/d27_coordinates.npz --budget 12
```
