# A second, non-isometric 391,004-point code in dimension 34

**Verified construction, not a numerical record.** This code ties the project's existing 391,004 directions. It does not regain the 391,008-point comparison of [P. Carder](https://doi.org/10.5281/zenodo.24619144). It is not isometric to our [preceding exact 391,004-point construction](../../../verifications/improved/dim34-octad-switches/README.md). No literature-wide priority or classification is asserted.

Both codes use the same 131,072 dense signs, 2,013 full signed octads (257,664 directions), and four rational heads. The ordinary sparse layers differ:

| Layer | Prior | This entry |
| --- | ---: | ---: |
| Signed stars | 112 | 160 |
| Signed roots | 2,152 | 2,104 |
| **All directions** | **391,004** | **391,004** |

The [80 antipodal star representatives](witness.json) store the exact changed star layer. In the ordinary raw coordinates place \(+4\) at the indicated center, \(\pm2\) at its four leaves, and zero elsewhere; include both signs of the full vector. Keep every signed root compatible with those stars and the four unchanged heads. The fixed dense and octad layers are inherited byte-for-byte from the earlier certificate and its four documented support edits. The replay checks the expanded coordinates and the exact layer proof separately. No solver result is needed to reproduce validity or non-isometry.

## Simple isometry obstruction

At common integer-coordinate scale the squared norm is 5,780,000. Two ordinary rows have inner product divisible by \(425^2=180625\). Consequently no such pair can give numerator 129,200, corresponding to normalized inner product **19/850**. Pairs within the unchanged heavy layer or with unchanged dense/octad rows make exactly the same contribution in both codes. Counting only the affected pairs between a heavy head and a star or signed root gives **0** in the old code and **8** in the new code, as verified with integer dot products. Thus the full Gram inner-product multisets differ by eight at this value, proving non-isometry independent of how either code is described or labeled.

## Discovery and verification

First filed in the Kravatskiy research project on **29 November 2026 UTC**. We held the old dense, octad and rational-head geometry fixed, enumerated allowed star supports, and selected the new signed stars jointly with the roots they displace rather than choosing either layer alone. See the original [34D star and octad construction](../../../verifications/improved/dim34-octad-switches/README.md) for its prior design and credit. Cite this scoped contribution by the specific commit and [repository citation guidance](../../../CITATION.cff).

Replay from the repository root: `python research/nonisometric_kissing_atlas/dim34-star-root-391004-20261129/verify.py` (NumPy; do not use `-O`). The verifier authenticates the frozen base and previous edit, proves both codes valid and counts the distinguishing pairs.
