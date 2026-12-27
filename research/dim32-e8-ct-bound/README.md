# A shell bound for 32 dimensions in blocks of 8, 12 and 12

Let $E$ be E8 scaled to minimum squared norm 4 and $K$ the Coxeter–Todd lattice of minimum squared norm 4. In the orthogonal sum $E\oplus K\oplus K$, any set of squared-norm-12 vectors with inner products at most 6 between distinct vectors has at most **430,562 points**. This rules out a gain over the [431,824-point four-block construction](../../verifications/improved/dim32-e8-split-triangles/) on this particular shell. Individual points may be chosen freely. Other scales, shells and lattices remain open.

Run `python verify.py` in this directory with Python 3.10+ and NumPy. [The verifier](verify.py) uses the [doubled E8 enumeration](../../verifications/improved/dim32-34-four-e8-blocks/verify.py) with inner products divided by two and the [K12 enumeration](../dim36-40-block-rebuild-20261227/verify_ct.py). All calculations use integers or exact fractions.

| Squared norms up to permutation | Upper bound including all positions |
| --- | ---: |
| 12, 0, 0 | 3,242 |
| 8, 4, 0 | 128,952 |
| 6, 6, 0 | 80,640 |
| 4, 4, 4 | 217,728 |
| **Total** | **430,562** |

These cases exhaust the shell since both lattices are even and $E$ has squared norms divisible by four. The local counts at squared norms 4, 6 and 8 are $(240,0,2160)$ for $E$ and $(756,4032,20412)$ for $K$.

## One block

For each dimension use the polynomial $f(x)=\prod_r(x-r)$ with $x$ the actual inner product and roots listed with multiplicity.

| Dimension | Roots | Upper bound |
| --- | --- | ---: |
| 8 | −12, −6, −6, 0, 0, 6 | 240 |
| 12 | −12, −9, −8, −4, −3, 1, 2, 6 | 1,501 |

The function is nonpositive on the integers from −12 to 6. The verifier expands $f(12t)$ in normalized Gegenbauer polynomials for the ambient dimension and checks that every coefficient is nonnegative, with positive constant coefficient $c_0$. By the spherical harmonic addition formula each basis polynomial gives a positive semidefinite matrix on the unit sphere. Summing over ordered pairs gives $c_0 N^2\le N f(12)$. Taking the integer part of the ratio gives the displayed bounds.

## Two blocks

**8 and 4.** Fix the vector of squared norm 8 in its position. The remaining vectors lie in the orthogonal sum of the other blocks, have squared norm 4 and have pairwise inner products at most −2. The squared length of their sum is at most $4n-2n(n-1)$, so there are at most three in total. This gives $3(2160+2\cdot20412)$.

**6 and 6.** Fix the first $K$ vector. The second vectors have pairwise nonpositive inner products. Join two whenever their inner product is strictly negative. Different connected components span orthogonal subspaces. For each component the Gram matrix $G$ has nullity at most one. Indeed, $6I-G$ is nonnegative and irreducible on a component of size at least two. If $G$ is singular, its zero eigenvalue corresponds to the largest eigenvalue of $6I-G$, which is simple by Perron–Frobenius. Singletons are nonsingular.

Choosing one vector per component gives an orthogonal family. The verifier forms the graph on all 2,016 lines of squared-norm-6 vectors, joining orthogonal lines. It finds an 8-clique and excludes a 9-clique. For a requested clique of size $k$, it removes $k-1$ independent sets and branches on the first remaining vertex used by the clique. The recursive call keeps all still eligible neighbors, including vertices from those independent sets. Thus the original Gram matrix has nullity at most eight. Its rank is at most twelve, giving at most twenty second vectors per first vector.

## Three blocks

Fix the last $K$ vector. The other two vectors form a code in the product of the minimum shells of $E$ and $K$, with the sum of the two inner products at most 2 between distinct pairs. We bound its size by **288** using a positive semidefinite kernel.

For $E$ the five relations are indexed by inner products $-4,-2,0,2,4$. For $K$ use nine relations with inner products $-4,-2,-2,-1,0,1,2,2,4$. At −2 use the first of its two columns for a common ternary label. At 2 use the second of its two columns for opposite labels. The labels come from the [36D quotient](../dim36-40-block-rebuild-20261227/).

The four rows in each call to `kernels` give entries for four symmetric matrices on the respective minimum shell. For each nonconstant matrix $M$ the verifier checks $M^2=aM$ with $a>0$ on the entire shell, proving positive semidefiniteness. Normalize each matrix to diagonal one, obtaining $U_i,V_j$ with $U_0,V_0$ all ones.

Form $F=\sum_{i,j} W_{ij} U_i\otimes V_j$ with

```text
 1   5   2  10
 7  35  14  70
17   1   0  36
 6  24  16  44
```

All weights are nonnegative and $W_{00}=1$, so $F$ minus the all-ones matrix is positive semidefinite. The verifier checks the 45 entries of the relation table. The diagonal is 288 and every entry with sum of inner products at most 2 is nonpositive. Summing over the code gives $N^2\le288N$. The choice of last vector gives the factor 756.

## Direct ternary quotient construction

A smaller upper bound of **237,624** applies if the [36D quotient rule](../dim36-40-block-rebuild-20261227/verify_ct.py) is imposed. Each nonzero word has total minimum squared norm 12. The sum of the minima for the label differences of any two words is at least 12. A word can use at most the product of the numbers of minimal lifts. The zero word contributes the axial kernel vectors.

In the doubled E8 coordinates, the lattice consists of integer octuples of common parity with sum divisible by four. Use the matrix $P$ in `ternary`. Its column and row sums ensure that right multiplication preserves this lattice. Since $P^T=-P$ and $P^2=-3I$, the image has index 81 and minimum squared norm 12. The labels are $xP\bmod 3$. Indeed, if $xP$ is divisible by three, $xP/3$ still satisfies both lattice congruences and $x=-(xP/3)P$. The 80 nonzero classes each have three minimal lifts of squared norm 4.

For $K$, the label counts at weights 4, 6 and 8 are 252, 224 and 252, with 3, 18 and 81 minimal lifts respectively. The largest distance in this quotient is 8.

* Axial vectors contribute at most $240+2\cdot756$.
* A weight-8 label in a given block occurs at most once. Two such words would have distance at most 8, even with their light entries in different positions. This gives $2\cdot252\cdot81\cdot3$ points.
* The two weight-6 entries must lie in the two $K$ blocks. Sharing either label leaves distance at most 8, so at most $224\cdot18^2$ points occur.
* For weight pattern $(4,4,4)$ fix one $K$ label. The $E$ distance is at most 4, so the other $K$ labels must be at distance 8 from one another. Each label lifts to a triangle spanning a two-dimensional plane. The verifier checks that triangles at distance 8 span orthogonal planes. At most six fit, giving $252\cdot6\cdot3^3$ points.

The 430,562 bound above uses the label partition only to describe matrix entries. It imposes no conditions on distances between labels.
