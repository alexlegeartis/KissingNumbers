# Provenance, credits and dated comparison (2026-12-27 UTC)

The exact public Gram basis is from G. Nebe and N. J. A. Sloane, Catalogue of Lattices, P48p:
https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/P48p.html
The live HTML SHA256 was eaec7003064f5a0ed7c0cb96dd37374fe6ef51e086f40422ec8422df9cf6111a.
All 2,304 integer Gram entries agree with the reproduction array. Independent integer Bareiss elimination
proves its positive definiteness and determinant one. Squared minimum six and complete minimal shell
cardinality 52,416,000 are established lattice inputs, not independently enumerated here.

Shuxing Yang et al., Large-Scale Autonomous Discovery of Kissing Number Constructions,
arXiv:2609.35051 (2026), §8, https://arxiv.org/abs/2609.35051, paired lifting framework.
Qiushi data source: https://github.com/Oxelra-AI/Qiushi-Engine-Kissing-Number-Research/tree/bbb7aafd78e7c04d7e88260998355b5f3fc40d5c/constructions/p48/data
p48p_gram.npy is unmodified git blob cbb3b00bbecad6666e0e287ab0760806ae2a51bf (CC BY 4.0, to extent applicable).
The 7,077-line class from that directory was a search candidate ancestor, not needed in this reproduction.
D. Kamenetsky, Improved lower bounds for the kissing number in dimensions 49 to 61,
arXiv:2611.01906 (2026), https://arxiv.org/abs/2611.01906.
Public code/table https://github.com/dimkadimon/KissingNumbers/blob/191165545b39fdc3099e6e0a46b9b5743410dc1b/README.md
lists 52,703,384 / 52,932,310 / 53,316,308 / 54,117,390 in 53–56.

Alexey Kravatskiy, signed P48p reassignment, public repository
https://github.com/alexlegeartis/KissingNumbers/tree/3c8988989cc0774d3a83b874940e9fde81ad949e/verifications/improved/dim49-59-p48-reassignment
kr.npz is unmodified certificate.npz git blob ee554e941b4e9da37a141a1ba6823ca57d461927.
Current main commit 3c8988989cc0774d3a83b874940e9fde81ad949e, README blob ca939122e55287f226b1596f55037370f65c6334, 26 Dec 21:24 UTC:
53 52,744,707; 54 53,006,555; 55 53,445,426; 56 54,359,819.
Our direct precursor is the author's still-open PR6:
https://github.com/alexlegeartis/KissingNumbers/pull/6, head 9708df92479a1d13be0d47d43b25d6572c4d09ab
with 53D 52,744,738. No more recent competing PR was visible at the dated check.
The original MIT notice remains intact. The current contribution changes joint line ownership and assignments,
not the inherited class, Gram, line matrices, tail geometry or retained exceptional families.

S. Ma, LLMCoSolver witness collection
https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses
d49.npz was an ancestor candidate source (unmodified git blob 24ccb828d8749c30e19e1003a1c0f688e9d7b657, not bundled).
Live main commit 2d4f6188f254d92d7dce4a47151230ec098d0829, README blob 8169a58c3006d6ba5ebb4f2b99cc418662738172
gives 52,737,088 / 53,001,789 / 53,436,866 / 54,342,652 in 53–56.
The October witness used earlier 7,387-line Kravatskiy data:
https://github.com/alexlegeartis/KissingNumbers/tree/d4c7815d8be6db7b491385326bb6010f4afcbef1/verifications/improved/dim49-63-p48-caps/october
The search-only arrays, including the earlier 7,077-line class and October witness, are omitted
from this minimal verification bundle; the actual sparse inserted rows and deleted indices are retained.
Their source attribution is preserved. No claim that the original mathematical tools or data originated here.

Preserve all original licenses, including MIT for Kravatskiy and Ma and Qiushi research CC BY 4.0.
The MITNC license supplied for author-owned prose/code does not alter upstream data permissions.
No claim of global priority or exact kissing numbers; current public comparator search is dated.

