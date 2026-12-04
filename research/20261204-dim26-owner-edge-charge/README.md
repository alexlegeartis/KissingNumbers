# 26D: charge individual midpoint edges, without selecting whole cycles

4 December 2026. **No new lower bound.** Tested a joint bank redesign, not insertion alongside an untouched incumbent. Starting from Takhanov's 201,212-point 26D stock, keep the 300 nonmidpoint off-equator guards. Allow dropping any existing midpoint ray and give each remaining ray any planar opposite-tail pair of squared norm 32, with freely chosen real angles. Also allow any subset of the 128 closest extra 27D rays defined below, and any compatible selection from the Leech equator. The resulting total is at most 201,212. The exact proof allows cutting owner cycles at any individual point instead of selecting full cycles. Other imported rays, other guard stocks and other body types remain open.

## Actual candidate bank

Use the same [immutable source certificates](../negative-results-20261130.md#26d-importing-any-extra-27d-midpoint-ray-requires-changing-more-than-planar-phases), and raw norm 128 as in those files. Across the complete extra 27D stock, test each midpoint body with the two coordinate-diagonal pairs `±(4,4)` and `±(4,−4)`, against the 300 original guards. Define the close bank to contain every extra body compatible with both pairs separately that has exactly eight same-axis body conflicts with either one of the two literal incumbent color classes. There are exactly 128 such bodies. This selection condition only identifies a stock: the final theorem does **not** require those original two axes/angles on any chosen ray. The 128 rays have 128 owner edges and touch no already-prepaid equatorial root. The old rays implicated by their same-phase product graph form one 256-ray component, with 256 old owner edges. We permit arbitrary changes across the entire old midpoint stock, not just this component.

## Geometry and count

An owner edge is an unordered pair of midpoint rays sharing an original Leech endpoint. They have body dot 64, so if both are selected their opposite-tail lines are exactly orthogonal. Every used original endpoint must be removed from the equator. Each source endpoint is used by at most two rays, and the original 64 roots prepaid by the fixed nonmidpoint guards are outside the eligible stock. Thus `2*(chosen rays) − (distinct used endpoints)` equals the number of realized owner edges, precisely the gain above the constant equatorial/guard budget.

For an old realized owner edge `(i,j)` and an imported edge `(a,b)`, let `g` be the raw body dot. Their four product inequalities require absolute cosine and sine of the angle between the two orthogonal frames to satisfy the respective bounds `C/32,S/32`, where
```
C=min(32,64−g(a,i),64−g(b,j))
S=min(32,64−g(a,j),64−g(b,i)).
```
Negative room or `C²+S²<1024` forbids coexistence, whatever the orientations. This tests pairs of *edges*, not entire cycles.

An exact matching assigns all 128 eligible new owner edges to distinct old edges from the 256-edge component. Each new edge has exactly 24 forbidden old edges in that component. So the score cannot increase: every realized new edge costs at least its matched old edge even after arbitrary surviving old guards, angles or missing rays within the cycles are dealt with (the 300 named nonmidpoint guards stay fixed). The certificate only relies on the conflict geometry and matching, not the result of a numerical search. It is not a classification of all 26D configurations.

Run `python verify.py path/to/d26_certificate.npz path/to/d27_certificate.npz` (NumPy). The only float matrix multiply represents small integers exactly.
