# Independent triangle orientations in 32 dimensions

There are **$2^{1056}$ pairwise noncongruent antipodal configurations** of **431,824 points** in this family. Letting opposite heavy vectors choose separately gives **more than $2^{2107}$ noncongruent configurations with trivial symmetry group** at the same size.

For every member, we specify **98,328 points** whose presence forces an upper bound of **431,824** on the norm-32 shell of $(L/2)^4$, where $L$ is the doubled E8 lattice. The other **333,496 points** may be replaced arbitrarily on that shell. This [completion bound](completion.md) applies to a shell with **5,202,169,910,043,264,960** points. The unrestricted 32D kissing number remains open.

The registered [split-triangle construction](../../verifications/improved/dim32-e8-split-triangles/) supplies the comparison. The new antipodal example exchanges 20,552 points and reduces the number of contacts by 258,768. A contact means a pair at angle 60 degrees.

| Example | Points | Contacts | Symmetry group order |
| --- | ---: | ---: | ---: |
| Registered example | 431,824 | 704,155,040 | |
| New antipodal example | 431,824 | 703,896,272 | 16 |
| New asymmetric example | 431,824 | 704,130,424 | 1 |

## Replay

Run the following in this directory with Python 3.10+ and NumPy. The optional direct check uses C++17 and OpenMP. The output directory must be new.

```sh
python verify.py --export points
c++ -O3 -march=native -std=c++17 -fopenmp ../../verifications/improved/dim32-e8-split-triangles/check_pairs.cpp -o check_pairs
OMP_NUM_THREADS=8 ./check_pairs points/d32.bin
OMP_NUM_THREADS=8 ./check_pairs points/asymmetric.bin
OMP_NUM_THREADS=8 python completion.py --export-fixed fixed.txt
```

Each binary file contains 431,824 rows of 32 signed bytes, without a header. Squared norms are 32 and distinct inner products are at most 16. Divide by $\sqrt{32}$ for unit vectors. Each direct check tests 93,235,767,576 unordered pairs. The indices in `fixed.txt` start at zero and work for both examples.

## Construction

Retain the axes, two-heavy products, equal-root triangles and [2,880-word frame](../../verifications/improved/dim32-e8-alternating-forms/) from the registered construction. Use the new [529 extra words](extra.txt). Each line lists four one-byte labels in hexadecimal. All signs occur in each four-root product.

A label is $x+16s$ with $x,s$ in $\mathbb F_2^4$. The local roots have squared norm 8 and labels satisfying $x\cdot s=1$. Each root label has two opposite lifts. Every other nonzero label has 16 lifts of squared norm 16, called heavy lifts. They lie on eight mutually orthogonal lines, with both signs on each.

For each heavy position $i$ and unordered pair of distinct root labels $a=x+16s$ and $b=x+16t$, the heavy label is $h=x+16(s+t)$, using binary addition. The three remaining positions in increasing order form a directed cycle. Choose an order of the two roots and place them on each edge in that order. The unused position is zero. Keep both signs of each root.

**Make this choice independently for each signed lift of $h$.** Each signed lift contributes three edges with four signings apiece. An order is forbidden for a lift if any edge can have inner product above 16 with a selected four-root word. The test is the same on opposite lifts, since every four-root product includes all signs. Of the $1,680\cdot8$ decisions on pairs of lifts, 1,056 allow both orders. Their counts by heavy position are $302,202,226,326$.

[The verifier](verify.py) checks all full edge products against the fixed base and one another. The only possible clashes between edges come from opposite orientations of a single comparison. A given signed lift takes only one order. Two distinct lifts of that label have nonpositive inner product and their light parts contribute at most 16. This proves independence for all choices simultaneously. The population is

$$
960 + 23,040 + 30,720 + 1,680\cdot16\cdot3\cdot4 + 3,409\cdot16 = 431,824.
$$

Read [the example bits](switches.txt) in the order of `choices()` in the alternating-forms verifier, skipping equal labels. Within a comparison, take the heavy representatives $v<-v$ lexicographically in alphabet order. Consume a bit only where both orders are allowed. The bit indexes the two orders starting at zero. In the antipodal example both lifts use that bit. In the asymmetric example $-v$ uses the complementary bit.

## Why these choices give different geometries

1. **Recover the lattice.** The axial vectors span the full space and include their negatives. The common circumsphere has unique center zero. The integer span contains $(2L)^4$ because the local roots generate $L$. Indeed the roots with two nonzero entries generate the even-coordinate part $2D_8$ and one odd root gives the other coset. The alphabet map to eight bits is additive, vanishes on $2L$ and takes all 256 values, so it identifies $L/2L$ with the label space. The labels of the two-heavy, equal-root and four-root products already have binary rank 32. Hence the integer span equals $L^4$.
2. **Recover the blocks and the two subspaces.** Every congruence acts orthogonally on that lattice. Its minimal vectors split into four connected components under nonorthogonality, one for each block. Thus it permutes blocks and acts linearly on their label spaces. Products on exactly two blocks use the same label $(0,s)$ on both, for every nonzero $s$. This identifies the high subspace and forces the same map on it in every block. Among three-block points the number carrying a given heavy label at a fixed position is 512 for $(x,0)$ with $x\ne0$, 768 for $(x,s)$ with $x,s\ne0$, and zero for $(0,s)$. This identifies the low subspace as well. Preserving root labels preserves $x\cdot s$, so the low map is the inverse transpose of the common high map.
3. **Fix the label action.** Count four-root words by position and low label. The four sorted frequency lists are distinct, which fixes the positions. The low labels whose four-position frequency vectors occur only once span $\mathbb F_2^4$. The common low map is therefore the identity, as is the high map. The verifier checks the ranks, connectivity, multiplicities and frequency conditions.
4. **Count the remaining sign actions.** Every root line is fixed. Two nonorthogonal roots must carry the same sign under the map. By connectivity the only remaining transformations are independent sign changes on whole blocks. They fix every antipodal member of this family. Distinct choices are recoverable from the signed heavy lift and its incident edges, giving exactly $2^{1056}$ antipodal classes here.

In the signed family the two bit strings for position $i$ have length $n_i$. A block sign change exchanges precisely those two strings. With $m_i=2^{n_i}$, the class count is $\prod_i \binom{m_i+1}{2}>2^{2108}$. Requiring unequal strings in every position gives $\prod_i \binom{m_i}{2}>2^{2107}$ classes with trivial symmetry group.
