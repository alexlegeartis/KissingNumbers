# 26D: an exact high-latitude cutoff with the axial and midpoint banks fixed

4 December 2026. **No new lower bound or global upper bound.** This is a simultaneous obstruction for a whole continuum of possible replacement points, not a local optimization of signed midpoint phases. It applies no matter how many equatorial, rational, or four pure-head sites are deleted, provided that the 192 noncentral axial rows and 8,832 integer midpoint rows from [Takhanov v0.2](https://github.com/k-nic/KissingNumbers/blob/77f0860bf93a745140e6e25481d3f60773b11441/version2/certificates/data/d26_certificate.npz) are all kept.

## Result

Let a proposed point in raw norm-squared 128 coordinates be `(b,x,y)`, with `b∈R^24`. If its squared transverse norm is **at least 253/400 of its squared norm** (i.e. `||b||≤(7/10)√96`), its only possible positions are the four old pure heads. Thus keeping the two stated banks prevents *any* profitable pure-head replacement by a bank at that latitude, with arbitrary real bodies, amplitudes, angles, and number of points. In particular it excludes a tempting body shrinkage to at most 2/3 of the original midpoint length while swelling the tails. A future carrier must change the axial or midpoint bank itself, or use shallower slopes. This does not exclude floating or rotating both banks jointly.

## Proof

Write `||b||=√96 γ`, and take `x,y` nonnegative by choosing the relevant signs of the four axial and four diagonal tail directions in the fixed stock. For each of the four noncentral axial tails (one signed coordinate equal to 8, the other zero), the same-tail body set consists of 48 sign-symmetric rows with frame matrix `128 I`. Thus the largest dot of those bodies with b is at least `√(128/48)||b||=16γ`. The two relevant axial constraints therefore give
```
0 ≤ x,y ≤ m = 8−2γ,    x²+y² = 128−96γ².
```
If γ=0, both coordinates have absolute value 8, yielding precisely the old heads. For positive γ≤7/10 the required sum of squares is greater than m². Even if the displayed region is infeasible, the necessary minimum of x+y in it is at its endpoint, where one coordinate is m (maximize the coordinate imbalance at fixed squared norm). Hence
```
x+y ≥ 8−2γ + √(64+32γ−100γ²) > 16−19γ/4.
```
The strict inequality follows by squaring the positive right-hand radicand comparison `√(64+32γ−100γ²) > 8−11γ/4`; the difference of squares is `γ(76−(1721/16)γ)>0` for `0<γ≤7/10`.

For each of the four diagonal midpoint tails (two signed coordinates of magnitude 4), there is a sign-symmetric subset of 2,176 bodies whose frame matrix is diagonal and at least `8192 I`. A body in the subset for the chosen signs therefore has dot at least `√(8192/2176)||b|| > 19γ` with b, because `8192·96 > 2176·19²`. Its complete dot with the new point exceeds `19γ+4(x+y)>64`, contradiction. No other layers are used.

## Exact replay of the finite premises

Run the following with the immutable source NPZ linked above. No geometric optimization or matrix approximations are required.

```python
import hashlib, pathlib, sys
import numpy as np
path = pathlib.Path(sys.argv[1])
assert hashlib.sha256(path.read_bytes()).hexdigest() == "35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec"
J = np.load(path)
A = J["added_integer"].astype("int64")
M = A[J["midpoint_rows"]]

def vectors_at(A, tail, symmetric_subset=False):
    B = A[(A[:, 24:] == tail).all(axis=1), :24]
    stock = set(map(tuple, B))
    assert len(stock) == len(B)
    S = B[[tuple(-x) in stock for x in B]]
    if not symmetric_subset:
        assert len(B) == len(S)
    return B, S

for tail in [(8,0), (-8,0), (0,8), (0,-8)]:
    B,S = vectors_at(A, tail)
    assert len(B) == len(S) == 48
    assert np.array_equal(S.T @ S, 128*np.eye(24, dtype=np.int64))
for x in [-4,4]:
    for y in [-4,4]:
        B,S = vectors_at(M, (x,y), True)
        assert len(B) == 2208 and len(S) == 2176
        F = S.T @ S
        assert np.array_equal(F, np.diag(F.diagonal()))
        assert min(F.diagonal()) == 8192
assert 8192*96 > 2176*19**2 and 76*16*10 > 1721*7
assert 400*128 - 4*49*96 == 253*128
print("Exact axial and midpoint frame cutoff verified")
```
