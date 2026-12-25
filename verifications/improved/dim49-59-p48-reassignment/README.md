# Signed P48p classes in dimensions 49–59

One class of **16,462 signed minimal vectors**, together with new choices of lattice isometries and extra assignments, improves all eleven counts in [S. Ma's LLMCoSolver table](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing#dimensions-49-59). These are explicit lower bounds. The comparisons use that release and do not establish global priority or optimality.

| Dimension | Ma | New lower bound | Gain | Tail lines | Assigned after removing collisions | Extra assignments |
|---:|---:|---:|---:|---:|---:|---:|
| 49 | 52,432,344 | **52,432,464** | +120 | 1 | 16,462 | 0 |
| 50 | 52,464,245 | **52,465,392** | +1,147 | 3 | 49,386 | 0 |
| 51 | 52,512,473 | **52,514,771** | +2,298 | 6 | 98,759 | 0 |
| 52 | 52,608,839 | **52,613,424** | +4,585 | 12 | 197,398 | 2 |
| 53 | 52,737,088 | **52,744,707** | +7,619 | 20 | 328,661 | 6 |
| 54 | 53,001,789 | **53,006,555** | +4,766 | 36 | 590,307 | 20 |
| 55 | 53,436,866 | **53,445,426** | +8,560 | 63 | 1,029,003 | 129 |
| 56 | 54,342,652 | **54,359,819** | +17,167 | 120 | 1,942,972 | 607 |
| 57 | 54,860,051 | **54,882,208** | +22,157 | 153 | 2,464,454 | 1,096 |
| 58 | 56,422,636 | **56,462,761** | +40,125 | 255 | 4,041,865 | 4,386 |
| 59 | 57,127,570 | **57,176,118** | +48,548 | 302 | 4,750,954 | 6,741 |

## Replay

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` from this directory with Python 3.10+ and NumPy. No other package, model, solver, network access or expanded shell is needed. The input is [certificate.npz](certificate.npz). The expected ledger is [claims.json](claims.json). The script checks the exact Gram fingerprint, all 135,490,491 pairs of the common class, the matrix identities, all ownership collisions, the extra assignments and all tail inequalities, including the exceptional families. Its only inherited geometric premises are the identity of the P48p Gram matrix, the lattice minimum of six and its shell of 52,416,000 vectors. See [the catalogue](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/P48p.html) and [Leech and Sloane](https://doi.org/10.4153/CJM-1971-081-3).

## Finding the class

The latitude construction, signed ownership and exceptional tail families build on the [Kravatskiy packages](https://github.com/alexlegeartis/KissingNumbers/tree/2e19e6ec44bdaf59193d0971c309221244b42fcf/verifications/improved) and [Ma's witnesses](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses). We started from Ma's 16,342 signed heads in 49D. We scanned the 26,208,000 minimal lines in both orientations. A blocker of a candidate is a selected head with raw scalar product above two. We kept a fixed pool of signed candidates with at most seven initial blockers.

The search first restricted the pool to at most four blockers and built the incompatibility graph there. It maintained the number of selected neighbors of each vertex and the identity of a unique blocker through an XOR accumulator. Moves replaced a single conflict or opened a small neighborhood and greedily refilled it. Neutral and temporarily losing moves allowed the search to reach 16,392. Ten rounds rescored the larger pool against the new incumbent and rebuilt the working graph from the incumbent and candidates with at most three current blockers. The successive class sizes were 16,411, 16,421, 16,430, 16,436, 16,442, 16,449, 16,450, 16,453, 16,460 and 16,462. The scans locate candidates. The proof uses the final literal class and needs no search or maximality assertion.

For higher dimensions we generated 1,600 matrices up to sign by walking the [P48p generators](../dim49-63-p48-caps/data/p48p_gens.npy). We scored both signs of each matrix by pairwise overlap of the transformed classes. Greedy insertions and repeated substitutions minimized this cost heuristically. Pairwise costs overcount triple collisions, so the final sizes use full 48-coordinate equality. After resolving duplicate ownership, each class has holes. We tested additional signed vectors against the surviving members of that class and the occupied world coordinates. For example, 59D admits 6,741 such additional assignments.

## Construction and proof

Let G be the supplied Gram matrix and use row vectors. All products of heads are in this metric. The common class X has squared norm six and distinct pair products at most two. The d-dimensional witness uses the fields prefixed by `d_`. Every matrix T in the ordered array `T` is integral and satisfies T G Tᵀ = G. For each tail line i, take X Tᵢ in the given order, skipping any signed vector already taken or in `reserved`. Then insert the rows of `extra_local` into their `extra_class` after applying the corresponding Tᵢ. The extra rows have norm six, satisfy the same raw cap of two in their final classes, and their images are distinct from each other, all earlier assignments and all reserved vectors. Equality here is signed, so the antipode is a separate choice.

Start with each shell point (x/√6,0). Delete the `retired` points, all reserved, and replace every assigned point by

    (x/√8, ±uᵢ/2).

All other equatorial points stay. The two signs over one head have product 1/2. For distinct heads the lattice minimum gives product at most three. In the same class we have the stronger bound two, giving 2/8 + 1/4 = 1/2. Between different classes the absolute tail-line product is at most 1/2, giving 3/8 + 1/8 = 1/2. Mixed and equatorial products are at most 3/√48. Pure tail points see at most 1/2 against ordinary mixed points by Cauchy–Schwarz.

In 49–53D normalize the `tail_lines` in `tail_metric` and take both signs as pure points. In 54–59D take uᵢ = (aᵢ + bᵢ√r)/√n with metric diag(w), and normalize each `pure` row separately. In 54–55D all tail rows lie in a space of dimension at most d−48, verified by rational elimination. The verifier checks the absolute products on distinct lines, the signed products of pure points and all normalizations.

### Exceptional families

Use the paired head h and tail z rows of each named family (minuscule, tetrahedral, cube and weighted where present). The two integers in its `_b` field give the rational B. Form

    (√(A/6) h, √B z),    A = 1 − B ⟨z,z⟩.

All h have squared norm six and are reserved. Thus no ordinary split has the same signed head. An equatorial point with a different head sees at most √A/2. Where A exceeds 1/4, the matching equatorial head is retired. At A ≤ 1/4 it is safe even if retained. Twice the product against an ordinary split is at most

    √(3A/4) + √(B/n) |⟨z,aᵢ⟩ + √r ⟨z,bᵢ⟩|.

The script tests this against one for every line. For two exceptional points with squared head fractions A,C and tail factors B,D, twice the product is

    ⟨h,k⟩ √(AC/9) + ⟨z,t⟩ √(4BD).

The two signs are retained. The verifier groups identical product pairs and uses rational comparisons with sign-aware squaring. For mixed irrational tail entries a rational outward bound with denominator 2⁶⁰ is used only when it suffices to prove the inequality. Pure versus exceptional products are checked by signed squaring. These checks cover all family pairs and imply distinctness.

The final count is 52,416,000 plus the two assignment columns above, plus the number of pure and exceptional points, minus the number of retired points. The existing dimension-specific tail data are unchanged. Ma's assignments are replaced entirely.

## Provenance

The [pinned comparison](comparison.json) is copied from the repository's 25 December 2026 review. The certificate uses the same Gram as [the repository copy](../dim49-63-p48-caps/data/p48p_gram.npy). The tail fields and reservations come from Ma's dimension files at commit `2d4f6188f254d92d7dce4a47151230ec098d0829`. The shared class, ordered transformations and extra assignments were recomputed for this package. The 49D seed and shell used for discovery follow the [source notices](https://github.com/seanmamasde/llmcosolver/blob/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses/SOURCES.md), including the [Qiushi Engine lifting vectors](https://github.com/Oxelra-AI/Qiushi-Engine-Kissing-Number-Research/releases/tag/lifting-vectors-2026-10-12), with changed basis, class selection and assignment. See [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), [Qiushi's terms](Qiushi-LICENSE.txt), [Ma's MIT notice](Ma-LICENSE.txt) and the [project MIT notice](../../../LICENSE). The 11-dimensional tail source is [Bianchi et al.](https://arxiv.org/abs/2606.10402).
