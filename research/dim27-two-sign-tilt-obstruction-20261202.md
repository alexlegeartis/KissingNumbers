# 27D: exact obstruction to two-sign out-of-plane midpoint tilts

Scope: on Takhanov's 210,108-point stock, rescale each of the retained paired midpoint bodies by sqrt(1−δ/96), for 0<δ<32. For a given old D3 tail line, orient its old unit axis v consistently and let n be the coordinate normal to its plane. Assign each complete antipodal midpoint packet either axis sqrt(1−δ/96)v ± sqrt(δ/96)n and tail radius sqrt(32+δ). The equator or any other layers may be dropped in the first count below. This is not an exclusion of arbitrary continuous rotations, distinct tilt amplitudes or changing the head carrier.

- A same-line pair with original body dot 32 cannot choose the same sign: the new axes coincide, and the maximum full dot is 32(1−δ/96)+(32+δ)=64+2δ/3. Exactly 4,413 disjoint same-line triangles of mutually body-dot-32 packets exist in the source. Two signs cannot keep all three vertices of any triangle. Thus at least 4,413 of the 13,248 paired packets cannot stay complete; a full-packet-only replacement must drop at least 8,826 points. The calculation does not bound additions from outside the family.
- With all 12 pure-tail poles fixed, every proposed tilted packet already fails its aligned pole for 0<δ<32. The old aligned dot 64 is multiplied by sqrt[(32+δ)(1−δ/96)/32]>1. Therefore enforcing only midpoint-to-midpoint constraints would have been too weak even if the two-sign clauses passed.

[Source certificate](https://github.com/k-nic/KissingNumbers/blob/77f0860bf93a745140e6e25481d3f60773b11441/version1/certificates/data/d27_certificate.npz); SHA-256 checked below. Per-class disjoint witnesses: 736,736,736,735,735,735 in lexicographic order. Exact integer verification after greedy construction checks both mutual products and disjointness; binary32 dot lookup is exact on these bounded integer coordinates.

```python
import hashlib
import sys
import numpy as np

raw = open(sys.argv[1], 'rb').read()
assert hashlib.sha256(raw).hexdigest() == '8b704bb49503e3a4f6ad6b567690a7a2a9abfb30600f453313eb0510e6d29a94'
stock = np.load(sys.argv[1], allow_pickle=False)
A = stock['added_integer'].astype(np.int32)
m = stock['midpoint_rows'].ravel()
C, T = np.split(A[m[::2]], [24], axis=1)
assert np.array_equal(A[m[1::2], :24], C)
assert np.array_equal(A[m[1::2], 24:], -T)
T = T * np.sign(T[np.arange(len(T)), np.argmax(T != 0, axis=1)])[:, None]
assert (np.sort(abs(T), axis=1) == [0, 4, 4]).all()
poles = A[(A[:, :24] == 0).all(1), 24:]
assert len(poles) == 12 and (np.max(T @ poles.T, axis=1) == 64).all()
w, counts = [], []
for t in np.unique(T, axis=0):
    ix = np.flatnonzero((T == t).all(1))
    X = C[ix].astype(np.float32)
    B = X @ X.T == 32
    used = np.zeros(len(ix), bool)
    for a in range(len(ix)):
        if used[a]: continue
        for b in np.flatnonzero(B[a] & ~used):
            common = np.flatnonzero(B[a] & B[b] & ~used)
            if len(common):
                c = common[0]
                used[[a,b,c]] = True
                w.append(ix[[a,b,c]])
                break
    counts.append(int(used.sum())//3)
w = np.asarray(w)
assert counts == [736,736,736,735,735,735]
assert len(w) == 4413 and len(np.unique(w)) == 3*len(w)
for i,j in [(0,1),(0,2),(1,2)]:
    assert (np.sum(C[w[:,i]]*C[w[:,j]], axis=1) == 32).all()
    assert (T[w[:,i]] == T[w[:,j]]).all()
```

Directional design consequence: do not rerun this two-sign carrier with a bigger search. An actual replacement must vary tilt magnitudes, add directions, change the poles, or use a different head geometry. No new lower bound.
