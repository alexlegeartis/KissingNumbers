# 27D: universal transverse mass budget for an arbitrary bank

4 December 2026. **No new lower bound.** The current repository's published 209,884-row 27D construction needs +225 to exceed [Takhanov's 210,108](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). A replacement funded solely by sufficiently large transverse tails cannot supply +225, regardless of the body carrier. Unlike fixed-radius tetrahedral packet tests, this bound allows different real tail norms and angles on every new row, and does not assume the transverse plane contains any of the original poles.

## Whole-code budget

Let C be any finite unit-vector code with off-diagonal products at most 1/2, in any ambient dimension at least three. Fix any three-dimensional subspace E, let r_x be the length of the orthogonal projection of x onto E, and put c=1/√2. Then
```
sum_{x∈C} (r_x−c)_+^2/(4r_x) < 1/(2√2),
```
with zero contribution for r_x=0. Nothing is assumed about spherical uniformity of the code or projected directions.

For any unit e in E, take exactly the m members with x·e>c. The projection of their sum is at most the length of that sum, which has squared norm at most m(m+1)/2. Therefore
```
sum_{x∈C} (x·e−c)_+ ≤ sqrt(m(m+1)/2)−mc < 1/(2√2).
```
The strict inequality follows from sqrt(m²+m)<m+1/2 (including m=0). Average over uniform e on the unit 2-sphere in E. A projection of length r has dot uniform in [−r,r], so its mean positive-part contribution is exactly (r−c)_+²/(4r). This establishes the budget. The weight is monotonically increasing for r>c; it works unchanged for mixtures. In other transverse dimensions only the averaging kernel changes, not the pointwise centroid bound.

## Consequences at 27D

* At most **224** sites of any such code can have r≥777/1000, i.e. at least 60.3729% of squared norm transverse. Starting from the published 209,884-row baseline, no addition or replacement consisting entirely of such sites can exceed 210,108 if all other surviving old rows are left as they are: even crediting all 209,884 old rows unconditionally, total is ≤210,108. This statement does not concern extending an already larger independent baseline.
* If the 12 old D3 poles in the pinned Takhanov basis are all kept, at most **61 further** sites can have r≥777/1000. Their preexisting r=1 terms consume most of the same budget. Any additional surviving high-latitude incumbents would only reduce the remaining allowance. Between these extremes charge each surviving pole and each new site in a single inequality.
* Thus before searching a large new outer bank, require the intended net gains to come at least partly from lower-latitude points or alterations of other layers, not from arbitrarily rotating this deep family. This does not exclude combinations with shallower new sites or a different incumbent.

The two integer comparisons reduce to the following purely rational checks, with each side before squaring positive:
```python
a,d = 777,1000
# 225 w(a/d) > 1/(2sqrt(2)).
assert (225*(2*a*a+d*d))**2 > 2*(452*a*d)**2
# 62 w(a/d) + 12 w(1) > 1/(2sqrt(2)).
assert (62*(2*a*a+d*d)+36*a*d)**2 > 2*(150*a*d)**2
```
