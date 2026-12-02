# 27D: no nonexpansive linear contraction of the entire 28D tail is competitive

Use the [same pinned 223,528-point 28D stock and verified direction-balanced 16,800 disjoint equator matches](dim26-all-tail-plane-projections-20261202.md). Leave all first 24 coordinates alone and apply any linear map $T:\mathbb R^4\to\mathbb R^3$ of operator norm at most one to the last four coordinates; normalize and keep an arbitrary subset. This permits singular values independently below one, rather than only orthogonal projection.

The norm-preserving directions are $E=\ker(I-T^\top T)$, a subspace of dimension at most three. Midpoint directions outside $E$ strictly shrink, and each such midpoint pair and its chosen equator root cause the same losses as before: for shrinkage of squared length $\delta>0$ they have pair raw dot $64+\delta$ and common squared norm $128-\delta$, while either midpoint has equator raw dot exactly 64. Keep two losses at each of the disjoint matched triangles and one loss at the other affected pairs.

The 12 tail lines span $\mathbb R^4$. Exact rank tests yield at most six lines, and at most 12,864 of the 25,600 old midpoint pairs, in any three-plane. A three-plane whose contained lines do not span it is covered by extending their independent span to three dimensions with some of the given lines. There are at least six globally matched banks outside $E$, hence at least $6\cdot1400=8400$ extra losses. The total is at most $223528-(25600-12864)-8400=202392<210108$. The certificate covers simultaneous arbitrary row removals, but not expansive maps, moving the body coordinates, independently changing tail directions, or a different carrier. This is not an upper bound for kissing in dimension 27.

Exact rank/count replay (use the pinned NPZ and matching verifier from the prior note):

```python
from itertools import combinations
from math import gcd
from functools import reduce
import numpy as np
from collections import Counter
X=np.load('d28.npz')['points'].astype('int64')
P=X[np.sum(X[:,24:]**2,axis=1)==32]
S=set(map(tuple,P))
H=Counter(r[24:] for r in S if next(i for i in r[24:] if i)>0 and r[:24]+tuple(-i for i in r[24:]) in S)
def det(a,b,c):
 return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
B=[]
for rows in combinations(H,3):
 v=tuple((-1)**i*det(*(r[:i]+r[i+1:] for r in rows)) for i in range(4))
 if not any(v):continue
 hit=[w for w in H if not sum(x*y for x,y in zip(v,w))]
 B.append((len(hit),sum(H[w] for w in hit)))
assert max(k for k,v in B)==6 and max(v for k,v in B)==12864
assert sum(H.values())==25600
print('max directions/weights',max(B), 'upper',len(X)-(25600-12864)-6*1400)
```
