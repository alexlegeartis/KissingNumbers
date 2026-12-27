# Four constructive kissing-number lower bounds in dimensions 53–56
Submitted contribution - Joshua Smandych, Polytechnique Montreal, 27 December 2026.
This extends the prior 51–53 dimensional contribution in PR #6.

## Claims and replay
K(53) >= 52,744,740; K(54) >= 53,006,672; K(55) >= 53,445,925; K(56) >= 54,362,027.
These are lower bounds, not exact kissing numbers or a priority claim.
Read manuscript.pdf or manuscript.tex for the complete pair-class proof. The supplied
two inherited arrays are sufficient to reproduce the final witnesses, with no search code
or complete shell enumeration. Requires Python 3 and NumPy (no solver, network, cluster or hidden file).
From the package root:
    cd joint_20261226
    python -IB exact.py
The original and independent fresh receipts are included. The fresh run reproduced all counts
and controls; it uses the known P48p squared minimum six and shell cardinality 52,416,000
as external mathematical inputs. Run python audit_provenance.py from the package root
for standalone exact source hash, positive-definiteness and receipt controls.

## Ownership and licenses
LICENSE-JOSHUA.txt contains the exact MIT + NO CLAUDE License (MITNC-1.0,
LicenseRef-MITNC-1.0) template, amended only for the copyright holder.
It applies solely to Joshua Smandych's original author-owned prose and newly written
standalone verification/audit code, not the original upstream data or their licensed portions.
It is not the ordinary MIT License and is not represented as OSI-approved.
signed_20261226/kr.npz is unmodified Kravatskiy data (upstream MIT).
signed_20261226/p48p_gram.npy is unmodified Qiushi data (CC BY 4.0 to extent applicable).
joint_20261226/joint.json contains derived signed assignments and rows selected in part from
upstream data; it is a mixed-rights artifact. No restrictive license is applied to any
upstream CC BY or MIT material; preserve the original permissions and attribution; only original author-owned prose and verifier are subject to MITNC-1.0. The original source notices are
reproduced unchanged. Search-only Ma and Qiushi candidate data are not bundled; nevertheless
their contribution to the candidate lineage is credited in SOURCES.md. The historical October
candidate source was derived from the public Kravatskiy data and is not bundled.
The license template itself is attributed to The Shop (2026), pinned source blob
52c7eee9b8e8f71d992f3824ba33809580a2261d:
https://github.com/the-shop/mitnc/blob/main/versions/MITNC-1.0/LICENSE

The author's original mathematical work and finite verification are AI-assisted;
no claim of independent human or formal Lean verification is made.
The target repository retains its MIT license. Please review the distinct scope before adoption; no additional restrictions are asserted over third-party material.

