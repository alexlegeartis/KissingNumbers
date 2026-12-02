# 26D: no normalized orthogonal tail-plane compression of the 223,528-point 28D stock

Use the pinned [28D input](../verifications/improved/dim28-takhanov-root-exchange/data/coordinates28_223528.npz) (SHA-256 3556adb1c32b26116bd83df0793e4eca0b007ca1c751da47c50d3e37cb66d5d2; raw squared norm 128). Take **any real 2-plane in the last four coordinates**, project the whole stock orthogonally onto the first 24 body coordinates plus that plane, normalize, and keep any subset. At most **191,760** points survive; Takhanov's 26D comparator is **201,212**. This does not rule out new bodies, mixed body/tail projections or reassigned tail lengths.

There are 25,600 disjoint equal-body midpoint pairs with opposite tails, in 12 tail lines. Each direction is weighted by 2,112 or 2,144 pairs. Exact rank-three determinant tests on all triples show a 2-plane contains at most three directions, with total at most 6,432 pairs. Write delta >0 for the removed squared tail length. An affected pair has new raw dot 64+delta and common squared norm 128−delta, so at least one member must be deleted.

Before selecting the plane, match 1,400 midpoint pairs in every tail direction to globally distinct retained equator roots with unchanged raw body dot exactly 64. Whenever that direction leaves the plane, each of these roots conflicts with both endpoints as well, since the denominator drops strictly. At least nine whole matched direction banks are out of plane. These disjoint triangles therefore force 12,600 extra deletions beyond the single deletion already charged for each affected midpoint pair. The total upper bound is 223528−(25600−6432)−12600=191760. The 16,800 equator matches and all 33,600 endpoints were independently checked via integer products, exact membership and no repetition.

## Exact replay

Save the pinned input as `d28.npz`. The candidate matching uses binary32 matrix products only on integer entries with sums bounded by 24·16², so all operations are exact. Each chosen product is also checked in signed integers.

```python
import hashlib
from pathlib import Path
import numpy as np
from collections import Counter
from itertools import combinations
from fractions import Fraction
raw=Path('d28.npz'); assert hashlib.sha256(raw.read_bytes()).hexdigest()=="3556adb1c32b26116bd83df0793e4eca0b007ca1c751da47c50d3e37cb66d5d2"
X=np.load(raw)['points'].astype('int16')
assert X.shape==(223528,28) and abs(X).max()<=16
A=X[(X[:,24:]==0).all(1),:24].astype('float32')
P=X[np.sum(X[:,24:].astype('int32')**2,axis=1)==32]
assert (np.einsum('ij,ij->i',A,A)==128).all()
S=set(map(tuple,P.tolist()))
P=[r for r in sorted(S) if next(i for i in r[24:] if i)>0 and r[:24]+tuple(-i for i in r[24:]) in S]
dirs=sorted(set(r[24:] for r in P)); H=Counter(r[24:] for r in P)
assert len(P)==25600 and len(dirs)==12 and set(H.values())=={2112,2144}
def cross3(a,b,c):
 for I in combinations(range(4),3):
  i,j,k=I
  if a[i]*(b[j]*c[k]-b[k]*c[j])-a[j]*(b[i]*c[k]-b[k]*c[i])+a[k]*(b[i]*c[j]-b[j]*c[i]):return False
 return True
assert max(sum(cross3(a,b,c) for c in dirs) for a,b in combinations(dirs,2))==3
mass=max(sum(H[c] for c in dirs if cross3(a,b,c)) for a,b in combinations(dirs,2))
assert mass<=6432
used=np.zeros(len(A),dtype=bool); cert=[]
for t in dirs:
 B=np.array([r[:24] for r in P if r[24:]==t],dtype=np.float32); found=0
 assert (np.einsum('ij,ij->i',B,B)==96).all()
 for b in range(0,len(B),64):
  D=B[b:b+64]@A.T
  for i,row in enumerate(D):
   ids=np.flatnonzero((row==64)&~used)
   if not len(ids):continue
   j=int(ids[0]);used[j]=True
   body=tuple(map(int,B[b+i]));assert int(A[j].astype('int64')@np.asarray(body))==64
   cert.append((j,*body,*t));found+=1
   if found==1400:break
  if found==1400:break
 print(t,found,flush=True)
 assert found==1400
assert len(set(r[0] for r in cert))==16800
print('max in plane',mass,'upper',len(X)-(len(P)-mass)-9*1400)
np.savetxt('dot-26-plane-matching-strong.txt',cert,fmt='%d')
```
