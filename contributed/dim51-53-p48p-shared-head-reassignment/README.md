# Three improved lower bounds in dimensions 51–53 (signed P48p lifts)

**Contributor:** Joshua Smandych ([@FusionSandwich](https://github.com/FusionSandwich)), Polytechnique Montréal, Montréal, Canada.

The following three lower bounds share one base class and certificate package:

| Dimension | Previous public signed-lift bound | New configuration size | Improvement |
|---:|---:|---:|---:|
| 51 | 52,514,771 | **52,514,772** | +1 |
| 52 | 52,613,424 | **52,613,431** | +7 |
| 53 | 52,744,707 | **52,744,738** | +31 |

The comparison is against the [public table at commit 3c8988989cc0774d3a83b874940e9fde81ad949e](https://github.com/alexlegeartis/KissingNumbers/blob/3c8988989cc0774d3a83b874940e9fde81ad949e/README.md), rechecked on 27 December 2026. These are constructive lower bounds, not exact kissing numbers or claims about all unpublished results.

## Construction and proof

We use the integral metric G of the [Nebe–Sloane P48p lattice](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/P48p.html), whose minimum squared norm is six and whose full minimum shell S has 52,416,000 vectors. These classical lattice facts are the only geometric external inputs (see also [Kamenetsky, 2026](https://arxiv.org/abs/2611.01906) and [Yang et al., 2026, §8](https://arxiv.org/abs/2609.35051)).

For each tail line j with representative t_j, let ||t_j||²=2 and |t_j·t_k|≤1 for distinct lines. Select disjoint signed subsets A_j of S satisfying h·h'≤2 for distinct heads within each A_j. Keep every unassigned head on the equator. Replace each assigned head h by the two vectors

```
(sqrt(3)/2 h, +sqrt(3)/2 t_j),
(sqrt(3)/2 h, -sqrt(3)/2 t_j).
```

Also add (0, ±sqrt(3)t_j). All vectors have squared norm six. Distinct minimum-shell heads have product at most three by applying the lattice minimum to their difference. All distinct-pair types are covered:

| Pair | Upper bound on scalar product |
|---|---:|
| Two equatorial heads | 3 |
| Equatorial and split, distinct heads | 3 sqrt(3)/2 |
| Two splits of the same head | 3(6−2)/4 = 3 |
| Distinct heads on the same line | 3(2+2)/4 = 3 |
| Distinct heads on different lines | 3(3+1)/4 = 3 |
| Pure tail and equatorial | 0 |
| Pure tail and split | (3/2)·2 = 3 |
| Two pure tails | −6 on the same line, at most 3 otherwise |

Hence normalizing by sqrt(6) gives a valid unit spherical kissing configuration. The number of points is 52,416,000 + Σ_j |A_j| + 2r with r tail lines.

### Sparse witness

The baseline is the [signed P48p reassignment](https://github.com/alexlegeartis/KissingNumbers/tree/3c8988989cc0774d3a83b874940e9fde81ad949e/verifications/improved/dim49-59-p48-reassignment). Use local class X, transformations T_j and tail representatives in `data/kr.npz`. Indices are zero-based. For each entry [j,I,Y] in `data/edits.json`, delete indices I from the j-th copy of X before deduplication; transform survivors by T_j; keep the earliest surviving occurrence of each signed integer 48-tuple. Finally add rows Y T_j on their specified lines, ignoring upstream extra assignments. All new additions must be globally distinct from the retained union and each other.

| Dimension | Tail lines | Deleted occurrences | Later duplicates discarded | Retained distinct heads | Inserted heads | Total assigned heads |
|---|---:|---:|---:|---:|---:|---:|
| 51 | 6 | 4 | 12 | 98,756 | 4 | 98,760 |
| 52 | 12 | 25 | 137 | 197,382 | 25 | 197,407 |
| 53 | 20 | 65 | 541 | 328,634 | 64 | 328,698 |

The discovery method uses a shared-head observation: if a signed head occurs in another class, deleting one occurrence need not reduce the union. We form candidate blocker sets against X, identify locally profitable compatible exchanges with this union accounting, and verify the final full removal and insertion sets. Discovery heuristics are not proof premises.

## Reproduction

From inside this directory, use Python 3.12 and NumPy:

```sh
python -IB verify.py
```

The verifier checks the SHA-256 pins of the three complete input arrays/edits and uses signed integer matrix arithmetic with explicit input bounds. It checks all 135,490,491 unordered pairs of the original 16,462-head class, every row norm, every exact isometry identity T_j G T_j^T = G, all tail norms and products, retained/addition within-class pairs and exact global head uniqueness. The addition pair counts are 65,834, 411,274 and 1,051,421, respectively. The full minimum shell need not be stored: every integer norm-six row is in the inherited shell by definition.

The included `verification.json` is an exact replay receipt for this package. The complete array and sparse witness suffice to reconstruct the configurations, independent of discovery code. The geometry proof relies on the cited P48p lattice minimum and cardinality; it does not independently enumerate the 52-million-point shell. The replay and a separate checking implementation were reviewed by independent AI agents, not an external human referee.

## Attribution and license

The local exchanges, proof presentation, sparse reassignment selection and verifier are the contribution. The original P48p metric and data, lift and retained base configurations are credited to their respective authors. See [SOURCES.md](SOURCES.md), [NOTICES.txt](NOTICES.txt) and [LICENSE-SCOPE.md](LICENSE-SCOPE.md). The contributor selects MITNC-1.0 for the author-owned material only; upstream MIT and CC BY 4.0 rights remain intact. The upstream maintainer can decide whether to adopt this separately licensed contribution.

**AI-use disclosure.** The author conceived the research ideas and directed the mathematical research. AI tools were used to execute and develop the mathematical arguments, implement and check computational and formal proofs, and draft the manuscript. This workflow was adopted in response to the rapid AI-driven changes in mathematical research and publishing.

This construction uses exact computational verification, not a formal proof assistant or numerical approximation.
