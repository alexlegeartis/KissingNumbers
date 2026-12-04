# Kissing configurations in dimensions 26 and 27

**3 December 2026.** The comparison counts are 201,212 in dimension 26 and 210,108 in dimension 27. The searches in this directory found no larger verified configuration.

## Constructions at the comparison counts

The [coordinate files, generators and verifiers](families/README.md) give 201,212 points in 26D and 210,108 in 27D. In 27D at least 84 pairwise noncongruent examples are fully antipodal, giving 105,054 real projective lines per example. In 26D, 80 rows can move independently while preserving all 201,212 points. The finite switch families contain at least 9,805 orthogonal congruence classes in 26D and 8,385 in 27D.

[Additional section coordinates and search outcomes](SEARCH.md) include four 201,192-point 26D sections, an independently replayable 32-class assignment table, and the scope of the unsuccessful exchanges.

## An exact five-dimensional subproblem

**Theorem.** A unit spherical code in five dimensions with inner products at most 1/2 and all coordinate magnitudes at most 1/2 has maximum cardinality 26. Equivalently, a five-dimensional kissing configuration containing the ten vertices of a regular cross-polytope has maximum cardinality 36.

Takhanov supplies a rational 26-point lower-bound witness. For the upper bound each sign orthant contains at most one point. A 27-point counterexample would leave five of 32 orthants empty. Signed permutations reduce the 201,376 possible sets of empty orthants to 131 cases. Integer bounds on square roots and a subdivision of the continuous squared-coordinate ranges exclude all 131 cases in 35,025 search-tree nodes. Coordinates equal to zero and non-strict contact inequalities are included. The published rational template passes the same interval tests as a positive control.

The self-contained checker and proof are in [capped_block](capped_block/README.md). From that directory run

```sh
c++ -O3 -std=c++17 check.cpp -o check
python3 replay.py d26_blocks.json
```

All four of Takhanov's five-coordinate blocks already attain this maximum. The cross-polytope formulation follows by placing its vertices at the signed coordinate axes. Their inner product constraints on all additional points are exactly the coordinate caps.

## Consequences for the 26D construction

With the 200,864 exterior points, 20 signed axes and 224 signed tetrad points fixed, **201,236** is an upper bound even when the remaining points can move anywhere in the real ten-dimensional kernel. The published construction has 201,212, leaving at most 24 points of possible gain within this family. Any strict gain requires deleting at least four of the original 104 rational rows. The [kernel proof](kernel26/KERNEL26.md) constructs 128 spherical caps of radius strictly less than 30 degrees covering the feasible region, then excludes the small exchanges by exact rational polytope clipping. A companion script checks the ceiling when a tetrad support or one signed axis is released.

The [rotated row calculation](rotations26/README.md) examines a separate family that leaves the ten-dimensional subspace. It covers every planar tail angle on 34,560 pairs of opposite Barnes–Wall complement directions. Donors with at most three incumbent conflicts always conflict with their own retained endpoint. No two such donors assigned to one endpoint can coexist. This prevents a net gain from any collection of these low-cost donors.

## Consequences for the 27D construction

* With the other added layers fixed, the exact optimum obtained by rebuilding the signed row midpoints is **210,108**. A census of all 1,036,800 row contacts leaves 672 eligible edges on 16 heads. Each head contributes at most four net points by the orthoplex bound. Takhanov attains all 64 net points. A second calculation allows 1,580 other original guards to be deleted and eligible shell points to return. For complete eight-point row replacements the same optimum holds. [Row proofs and verifier](row27/README.md)
* Keeping the exterior and using normalized integer directions of squared numerator norm at most 32 in the eleven-dimensional kernel, every exchange that inserts a new direction and deletes at most twelve old ones loses at least two points. The proof enumerates 387,071,038 numerator vectors and 1,112,651 connected unions of conflicting incumbent points. [Scope and replay](rays27/README.md)
* Keeping every point outside the eight-dimensional reference octad, the original 112 octad points are the entire set of admissible unit vectors in that subspace. [Continuous octad verifier](row27/verify_octad.py)

## Inputs

Takhanov's numerical bounds, input coordinates and rational template are attributed to his two releases. The five-dimensional checker includes an unmodified copy of the mathematical frame data from the pinned revision. The other checkers take the corresponding upstream certificate directory or coordinate file as documented. Run Python with assertions enabled. NumPy and a C++17 compiler suffice.

* [Takhanov, version 0.1, including the 27D certificate](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version1)
* [Takhanov, version 0.2, including the 26D certificate](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2)
* [Project comparison before this calculation](https://github.com/alexlegeartis/KissingNumbers/tree/33a2d073fab587433f3d0a6f906d0576ee236ef4)
