# Lifting the P48p shell to dimensions 49–59

On 29 December 2026 a search on the shortest vectors of P48p increased
the [27 December bounds](../dim49-59-p48-exchanges/) in all eleven dimensions.
The comparison is against the certificates in repository revision
`de3e44d961d94798916849defe1ae330709b1f6d`. These are constructive lower
bounds. The search gives no upper bound or guarantee of global priority.

| Dimension | Previous | Assigned heads | New lower bound | Gain |
|---:|---:|---:|---:|---:|
| 49 | 52,432,502 | 16,505 | **52,432,507** | +5 |
| 50 | 52,465,506 | 49,515 | **52,465,521** | +15 |
| 51 | 52,515,008 | 99,024 | **52,515,036** | +28 |
| 52 | 52,613,938 | 197,966 | **52,613,990** | +52 |
| 53 | 52,745,725 | 329,732 | **52,745,772** | +47 |
| 54 | 53,009,079 | 592,917 | **53,009,145** | +66 |
| 55 | 53,452,223 | 1,036,075 | **53,452,369** | +146 |
| 56 | 54,382,653 | 1,966,839 | **54,383,079** | +426 |
| 57 | 54,918,662 | 2,502,700 | **54,919,358** | +696 |
| 58 | 56,560,369 | 4,145,723 | **56,562,233** | +1,864 |
| 59 | 57,311,506 | 4,895,586 | **57,314,009** | +2,503 |

## Offline verification

Use Python 3.10+ and NumPy, with assertions enabled. Keep the adjacent
[exchange](../dim49-59-p48-exchanges/) and [tail](../dim49-59-p48-reassignment/)
packages in place. From this directory run

```sh
OPENBLAS_NUM_THREADS=1 python3 -B test_verify.py
OPENBLAS_NUM_THREADS=1 python3 -B verify.py
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --expanded
```

Both modes reconstruct all **15,832,582 signed assignments** in **971 classes**,
apply all isometries, compare full signed 48-tuples separately in each
dimension and check the tail geometry. The default mode checks the 16,500
initial heads once, constructs the list of forbidden initial heads for each
additional vector, and tests all remaining pairs within each class.
The expanded mode computes the products of all **129,075,176,050 unordered
within-class pairs** in the final coordinates. The two modes share the
decoder, the uniqueness tests and the tail proof. Pairs in different classes
are covered by the inequality below.

The inherited lattice inputs are the [catalogued Gram matrix of P48p](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/P48p.html),
its minimum squared norm 6 and the 52,416,000 shortest vectors
([Leech and Sloane, §5.7](https://neilsloane.com/doc/Me14.pdf)).
The code pins the Gram matrix and checks the norms of the vectors used.
The matrix products performed with binary32 have integral inputs, with
each absolute sum bounded by 48 times the maximum absolute entries of
the two factors. The checker verifies a bound below 2²⁴ for these products,
so every partial sum is exact. The tail checker uses integer and rational
arithmetic, including outward bounds for radicals.

## Why the lift works

Let S be the signed shell and write the inner product in the Gram metric G.
For distinct x and y in S the lattice minimum applied to x − y gives
⟨x,y⟩ ≤ 3. Take lines with unit representatives uᵢ in dimension d − 48
and |⟨uᵢ,uⱼ⟩| ≤ 1/2 for distinct lines. Assign a disjoint set of signed
heads to each line. Within each set require ⟨x,y⟩ ≤ 2 for distinct heads.
The two antipodes x and −x are distinct heads.

Start with the equator (x/√6, 0) for x in S. For each assigned head on
line i replace that point by the two points (x/√8, ±uᵢ/2). Each is a unit
vector and the two have inner product 1/2. For distinct heads on the same
line the product is at most 2/8 + 1/4 = 1/2. On different lines it is at
most 3/8 + 1/8 = 1/2. Two distinct equatorial points have product at most
3/6. An equatorial point and a split point have product at most 3/√48.
Pure unit tails have product at most 1/2 with any ordinary split point.

The [tail check](../dim49-59-p48-reassignment/verify.py) reconstructs all
lines, pure points, exceptional points and equatorial retirements. It checks
their dimensions and products, including exceptional points against the
other families. The assignment checker excludes the reserved signed heads,
including the retired ones. Each split gains one point. Thus

```
lower_bound = 52,416,000 + assigned + pure + exceptional − retired
```

For example, the 59D construction uses 302 lines and has
52,416,000 + 4,895,586 + 103 + 2,368 − 48 = **57,314,009** points.

## How the assignments were found

The search used the same 48-dimensional lattice as the earlier lifts.
Scanning both signs on 26,208,000 minimal lines gave 552,874 alternatives
having one to five conflicts with the earlier class of 16,500. Combining
these candidates, the class and earlier alternatives gave 608,501 distinct
signed vectors. Two candidates conflict locally if their product exceeds
two. After the line isometries, a repeated signed vector on different
lines gives a second type of conflict.

For an insertion, record which current assignments must be removed.
A change preserving the number of points can free an occupied vector.
Combining two compatible sequences of changes that share a removal can
give a net gain of one. Repeated passes retain disjoint improvements.
Optimizing one class from 53D in isolation yielded **16,505** heads. It
gives 49D directly. In 50D three isometric copies are disjoint. In 51–53D
the search chose images with few costly overlaps, then adjusted the
assignments together. For 54–59D the earlier line isometries were kept
and the enlarged candidate set supplied replacements.

## Certificate format

[edits.npz](edits.npz) extends the previous signed dictionary of 309,648
vectors by the 28,880 rows in `extra`. For dimension d the two-column arrays
`d_drop` and `d_add` contain zero-based (line, local row) pairs. Apply
the edits to the [previously encoded lists](../dim49-59-p48-exchanges/#what-is-stored)
before multiplying the surviving rows on the right by the matrices `d_T`.
These are the final isometries and each satisfies T G Tᵀ = G. Removing a
missing index, adding an existing index or repeating an edit fails the check.
The fields `removed` and `inserted` in [claims.json](claims.json) count
these local changes. If a matrix changes, the corresponding global vectors
can change even for unchanged local indices. The verifier reconstructs and
compares every ledger field. No search program or random seed is needed.

The reused geometry and attribution are documented in the
[earlier package](../dim49-59-p48-reassignment/), including its Ma and
Qiushi license files.
