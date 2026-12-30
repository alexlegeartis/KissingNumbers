# Rebuilding large layers in dimensions 26–28

All three configurations match the [tabulated lower bounds](https://cohn.mit.edu/kissing-numbers/)
as of 29 December 2026. Each is nonisometric to its own starting configuration.
The sizes are unchanged.

| File | Points | Rows of squared norm 128 replaced | Contacts at 60° | Pairs checked |
|---|---:|---:|---:|---:|
| [code26.npz](code26.npz) | 201,236 | 12,288 | 441,261,215 | 20,247,863,230 |
| [code27.npz](code27.npz) | 210,108 | 36,864 | 424,289,038 | 22,072,580,778 |
| [code28.npz](code28.npz) | 225,072 | 73,728 | 407,000,704 | 25,328,590,056 |

We counted replacements in a common coordinate system. The old and new lifts
are disjoint, as are the two sets of equatorial points removed to accommodate
them. In 28D we replaced 49,152 lifts and restored 24,576 equatorial points,
removing 24,576 others. In 26D we also fitted 190 directions represented by
vectors of varying lengths.

## Reading the coordinates

In each code file, `fixed` contains integer vectors of squared norm 128.
The integer directions in `rays` account for the remaining points. This
array is empty in 27D and 28D. The first 24 coordinates use the original
Leech lattice coordinates. [geometry.py](geometry.py) lists the indices of
the octad $I$. Normalize each row separately to obtain unit vectors.

```python
import numpy as np
with np.load('code26.npz', allow_pickle=False) as data:
    x = np.vstack([data['fixed'], data['rays']]).astype(np.float64)
x /= np.linalg.norm(x, axis=1, keepdims=True)
```

Use the original integers to check the 60° constraint. [check.cpp](check.cpp)
checks every pair of rows of squared norm 128 using integer arithmetic.
[verify.py](verify.py) proves strict separation for all other pairs. A bound
on the product of the norms guarantees exact binary64 dot products between
a ray and a fixed row. The check between two rays uses arbitrary-precision
integers.

## Distinguishing the configurations

The number of points of any given contact degree is invariant under isometries.
The `--before` option in [verify.py](verify.py) reconstructs the earlier layers
from the `prior` field of each background file. One degree in each dimension
already distinguishes the two configurations.

| Dimension | Contacts per point | Points before | Points after |
|---:|---:|---:|---:|
| 26 | 4,473 | 5,634 | 5,894 |
| 27 | 1,434 | 0 | 2,016 |
| 28 | 1,553 | 512 | 4,160 |

* **26D.** We started with 1,408 movable points. Before replacing the layer,
  we returned the 1,218 points with small inclinations to the equator.
  [background26.npz](background26.npz) stores the background and
  [seed.npy](seed.npy) the starting directions for the remaining 190 points.
  We fitted and rounded the 190 rays separately for each configuration.
* **27D.** We used [Takhanov's coordinates in the project archive](../dim27_discrete_20261121/data/).
* **28D.** The starting configuration is the earlier `balanced.bin` example
  expressed in the original Leech coordinates. It has 406,994,560 contacts.

All inputs needed to reproduce both sides of each comparison are included.

## Classification and scope

The [proof](PROOF.md) concerns square replacements on an octad with specified
sets of sites occupied. Each of the 1,024 required sites in a family can
choose its own pair of original axes and its own continuous rotation angle.
Exactly 64 assignments of unordered axis pairs remain. [planes.py](planes.py)
checks this for every family used here. Allowing extra squares anywhere in
the same planes gives the following sharp limits for constructions using
square replacements alone.

| Dimension | Maximum squares | Attaining example |
|---|---:|---|
| 26 | 1,088 | [core26.npz](core26.npz) |
| 27 | 3,168 | [core27.npz](core27.npz) |
| 28 | 6,336 | [core28.npz](core28.npz) |

For the full configurations with outer layers, we fix each family's original
pair of tail directions. [families.py](families.py) enumerates compatible
combinations of the 64 choices per family. The function `compatible` in
[assemble.py](assemble.py) tests two families by maximizing the dot product
in each block. The second block contributes 64 for equal frame labels and
$32-16B(f,g)$ otherwise. The first contributes 32 for equal lines and
$16B(p,q)$ otherwise. Independent signs allow us to add the absolute dot
product of the tails. When two families share sites, orthogonality of the
first-block lines ensures that they remove disjoint sets of original axes.

[audit.py](audit.py) checks entire families. The retained equatorial
background points lie on the shell outside the groups being changed.
Each new head is the midpoint of two removed points, so the two original
inequalities imply the bound against every other shell point. For each
frame $f$ the audit maximizes the products of all new heads and all restored
points against the remaining background rows. Within one family it checks
first-block products separately for each common tail direction. For distinct
tail directions the tails are orthogonal, and at different sites the two
other blocks together contribute at most 64. In 26D the audit also checks
the rays of each choice against its full configuration.

This gives 64, 4,096 and 163,584 distinct coordinate sets respectively.
The degree comparison above distinguishes each selected example from its
own starting configuration. The count is for coordinate sets. It gives no count of isometry classes.

A [separate check](MIDPOINTS.md) rules out adding a single point to any of
the three selected full configurations if its projection is the midpoint
of two distinct Leech shell points. The tail coordinates may be arbitrary
real numbers.

## Reproduction

Use Python 3.10+, NumPy and g++ with C++17 and OpenMP. Run these commands
from this directory. The example reserves CPU 127 on a host with 128 logical
CPUs. Adjust the affinity and thread counts to suit your host.

```sh
sha256sum -c SHA256SUMS
taskset -c 0-126 python -B verify.py --before --threads 16
taskset -c 0-126 python -B audit.py --threads 12
taskset -c 0-126 python -B planes.py
taskset -c 0-126 python -B probe.py --threads 16
```

To check just the six coordinate files, use the first two commands and
omit `--before`. The saved logs are [verify.log](verify.log),
[audit.log](audit.log), [planes.log](planes.log) and [probe.log](probe.log).

Running `python -B families.py` rebuilds and overwrites all six coordinate
files. To repeat the optional numerical search for rays on Linux, install
SciPy and run `python -B fit.py --threads 8`. This writes `fitted.npy` in
catalog order. Verification of the supplied coordinates is independent of
that search.

The shell generator, label basis and input data come from KissingNumbers.
See the [license](LICENSE).
