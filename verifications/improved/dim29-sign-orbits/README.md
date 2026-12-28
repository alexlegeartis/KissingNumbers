# 232,936 points in 29 dimensions

An antipodal configuration improves [Takhanov's version 7](https://github.com/k-nic/KissingNumbers/blob/c532a4d478076fa2c3eabc0fdc120cc8911d8343/version7/certificates/dim29/r29_232932.npz)
by **four points**. The two configurations have 232,496 points in common.
The exchange removes 436 rows and adds 440. The construction also gives
at least $2^{411}$ pairwise noncongruent configurations of the improved size
by varying the exterior.

## Check the bound

Run in this directory with Python 3.10+ and NumPy. The coordinate files
and all choices needed for the proof are included. The optional C++17
check accepts both the antipodal example and the indexed variants.

```sh
python verify.py --family --export points29.bin
g++ -std=c++17 -O3 -march=native -fopenmp check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=12 ./check_pairs points29.bin
```

Each row consists of 29 signed bytes in the original coordinate order,
without a header. Divide by $\sqrt{128}$ for unit vectors.
Among the **27,129,473,580** unordered pairs, **395,142,688** have
scalar product 64, the largest value. There are **116,468** opposite
pairs. The C++ check takes all pairs directly. The Python check uses
opposite pairs and exact integer values in binary32. All partial sums
have magnitude at most 128 by Cauchy–Schwarz.

The Python check also verifies every pair of the parent configuration.
The original file is optional. Pass `--source /path/to/r29_232932.npz`
to compare it coordinate by coordinate. [The ledger](claims.json)
records separate SHA-256 digests of the source file and the two sorted
coordinate lists.

## Rebuild the section

Use the zero-based octad $I=(0,2,4,5,6,10,11,23)$, the remaining 16
coordinates of the first 24, and the final five coordinates. A point
of the section has zero middle block. Keep all 40 points supported
entirely on the last five coordinates. This leaves 232,128 fixed rows
including those 40. In [section.npz](section.npz) a bit $j$ of a mask
selects a copy of the exterior representative with block $i$ negated
when bit $i$ of $j$ is set.

The other points use just the octad and the last five coordinates.
The table groups them by the two squared norms.

| Octad | Last five | Shape of the last five | Before | After |
|---:|---:|---|---:|---:|
| 128 | 0 | All zero | 208 | 208 |
| 96 | 32 | Two entries of magnitude 4 | 60 | 64 |
| 64 | 64 | Four entries of magnitude 4 | 384 | 384 |
| 64 | 64 | One entry of magnitude 8 | 152 | 152 |
| | | **Total** | **804** | **808** |

For the 384-point layer take the 48 rows of `seeds`. Keep the octad
fixed and independently flip the signs on the subsets $\{0,2,4\}$ and
$\{1,2,3\}$ of the last five coordinates. Include the negatives of
all four results. There are 16 seeds for each omitted position 0, 1
and 4. Each group contributes 128 points. For the other three layers
take the 212 rows of `tips` and their negatives. The sum is
$232128+48\cdot8+212\cdot2=232936$.

### How the 48 seeds were chosen

We tested groups of sign changes in the last five coordinates. With
the two generators above, each nonidentity change flips at least two
of the four occupied coordinates of a seed. This puts the four copies
at the required distance. Starting with the 2,160 octad vectors of
squared norm 64, we kept the full orbits compatible with every fixed
point. This gave 2,000 candidate orbits. We searched for independent
sets in their conflict graph by inserting an orbit, removing its
neighbors and refilling the vacancies, allowing temporary losses.
We scored different sets of 48 by reoptimizing the other three layers.

[search.py](search.py) regenerates the 2,000 options, locates all
selected orbits and constructs the last finite problem. Its octad roots
are the 112 signed permutations of $(4,4,0,0,0,0,0,0)$ and the 128
signings of $(2,2,2,2,2,2,2,2)$ with even sign parity. Doubling a root
gives the norm-128 list. Sums of two roots with scalar product 0 or 16
give the norm-64 and norm-96 lists, respectively. For each distinct
tail among the fixed points we impose the largest octad product.

After fixing the 48 seeds there are 596 candidate pairs. Two conflict
if the absolute scalar product between representatives exceeds 64.
Running `python search.py --optimize` with OR-Tools gives an optimum
of 212 pairs in this restricted graph. This is solver evidence about
the last step only. The lower bound follows directly from the
coordinates, independently of the optimization.

## An indexed family at the improved size

```sh
python verify.py --index 0 --export variant29.bin
./check_pairs --variant variant29.bin
```

The index ranges from zero to one less than `family_size` in
[claims.json](claims.json). Without `--index`, the exported file
is the antipodal example even when `--family` is requested.

Starting with the [independent exchanges in the older 29D configuration](../../../research/29-independent-switches-20261228/),
we retained the exchanges supported outside the rebuilt section.
We combined groups of up to three exchanges and enumerated additional
compatible selections of the same size within each group. We selected
groups with disjoint rows and no conflicts across groups.

[family.npz](family.npz) specifies the following disjoint selections.

* Keep 230,600 common rows. The verifier obtains these by deleting
  both signs of `replaced`, the first binary selection and both signs
  of the first option of each block from the antipodal example.
* Keep 292 fixed rows without their negatives, stored in `pinned`.
* Choose either of two antipodal sets of 128 rows in `double`.
* For block $i$, choose any one of its $m_i$ sets of $k_i$ vectors
  and independently the negative of any one of these sets.
  The 133 shapes $(m_i,k_i)$ specify consecutive pieces of `options`,
  which index `vectors`. The two sides contribute a total of 1,916 rows.

[family.py](family.py) checks every within-option product and all
products which can occur across choices. Distinct indices give
distinct sets because the vector lists do not overlap across blocks
or sides, and no block repeats an option. The number of indices is
$2\prod_i m_i^2>2^{411}$.

### Why different indices are inequivalent

An orthogonal map preserves the set of rows whose negatives are
missing. On these rows join two vertices if their scalar product is
below $-64$. The 292 fixed rows are all unpaired. The product checks
exclude edges between different blocks or between a block and the
fixed rows. Each variable component has at most $2k_i\le48$ vertices.
The unique 64-vertex component of the fixed rows can therefore be
recognized in every member.

Starting with that component as the reference set, compute the sorted
list of scalar products with it for each unpaired row. Keep fixed rows
whose lists cannot occur among variable rows. When the component of a
row has size at least 24, only blocks with $k_i\ge12$ need to be
considered as possible competitors. All comparisons use the entire
pool of potential variable rows, so this rule selects the same
invariant subset for every index.

After three rounds the reference set can be distinguished point by
point. To check this, repeatedly color each reference row by its old
color and the multiset of pairs of neighbor color and scalar product,
starting with one color. Singleton colors force each row to be fixed.
Two further rounds use products in reference order, with this singleton
check before each round. The resulting 292 rows have distinct colors
and rank 29 modulo 101, hence also over the reals. An orthogonal map
between two members fixes a spanning set pointwise and is the identity.
