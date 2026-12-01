# 26D: exact continuous midpoint-component motion

This does not improve Takhanov's 201,212. Start with the [pinned v0.2 certificate](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2), norm squared 128, inner-product cap 64. Write each of the 4,416 antipodally tail-paired midpoint bodies as `(b, ±t)`, where `||t||²=32`. Keep all equator points, all 196 other integer points and all 104 rational points fixed. The graph on midpoint bodies with ordinary dot exactly 64 forces tail lines to be perpendicular along each edge, so rotations must be shared within a connected component. It has 1,082 components.

At the original phases, 954 components are pinned against infinitesimal rotation in either sign by the nonmidpoint integer guards. Each of the remaining **128 four-body components can independently rotate by any angle from -1/22 to +1/22 radians**, keeping the full 201,212 points. This is different from flipping the finitely many components of the stronger dot>32 graph in the 30 November ledger.

For each moving pair and fixed added ray, write its constraint as `|B cos(theta)+D sin(theta)|<=P`, where the original signed tail dot is B and its quarter-turn dot is D; rational guards are tested after clearing the actual denominator. In every allowed moving component the computed slack satisfies `P-|B|>=|D|/22`; this suffices on the entire interval by `|sin(theta)|<=|theta|`. Equatorial guards do not depend on rotation. For two different components originally on opposite tail lines, their ordinary dot is at most 56, and their new absolute tail product is at most `32*2/22<8`. Components originally on the same tail line have ordinary dot at most 32 and every tail contribution is at most 32. Within each component all pairs rotate together. Thus this is a simultaneous exact box of motions, not just first-order feasibility.

Optional source-Leech replay: among the 64 deleted roots not incident to a midpoint, eight have a strictly stronger flexible than fixed ordinary midpoint blocker on each of the two tail axes. This suggests a nontrivial family for a simultaneous donor-and-phase search, but neither states that these sets are disjoint nor clears their other blockers. The existing 104 rational points must also be included when testing any new donors.

```python
import collections, hashlib,sys
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
cert=sys.argv[1]
assert hashlib.sha256(open(cert,'rb').read()).hexdigest()=='35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec'
A=np.load(cert)
X=A['added_integer'].astype('int64'); M=A['midpoint_rows']
U,ix=np.unique(X[M,:24],axis=0,return_inverse=True)
assert len(U)==4416 and np.all(np.bincount(ix)==2)
T=np.zeros((len(U),2),dtype='int64')
T[ix]=X[M,24:]
assert np.all(abs(T)==4)
assert np.all((T[ix]*X[M,24:]).sum(1)**2==32**2)
T[:,1]*=np.sign(T[:,0]);T[:,0]=4
F=U.astype('f4')
assert np.max(abs(U))<=8
G=F@F.T
E=G==64
nn,c=connected_components(csr_matrix(E),directed=False)
assert np.all((T[:,1,None]!=T[None,:,1])[E])
assert not np.any(G[~np.eye(len(U),dtype=bool)]>64)
Y=X[np.setdiff1d(np.arange(len(X)),M)]
Q=A['fraction_numerators']
ds=A['fraction_denominators']
J=T[:,::-1].copy();J[:,0]*=-1
status=[]
for V,d in ((Y,np.ones(len(Y),dtype='int64')),(Q,ds)):
 assert max(abs(V).max()*24*8,64*d.max())<2**61
 P=64*d-U@V[:,:24].T
 B=T@V[:,24:].T
 D=J@V[:,24:].T
 assert np.all(abs(B)<=P)
 z=(abs(B)==P)
 pos=((z & (B* np.sign(D)>0))|(z & (B==0)&(D!=0))).any(1)
 neg=((z & (B* np.sign(D)<0))|(z & (B==0)&(D!=0))).any(1)
 status.append((pos,neg))
def tab(s):
 a,b=s
 return collections.Counter((int(n),bool(a[c==k].any()),bool(b[c==k].any())) for k,n in enumerate(np.bincount(c)))
print('contact components',nn,'size histogram',sorted(collections.Counter(np.bincount(c)).items()))
print('integer-only sign prohibitions',dict(tab(status[0])))
print('combined sign prohibitions',dict(tab(tuple(a|b for a,b in zip(*status)))))
from fractions import Fraction
s=tuple(a|b for a,b in zip(*status))
locked=np.zeros(nn,dtype=bool)
locked[c[s[0]|s[1]]]=True
free=~locked[c]
assert int(sum(free))==512
for V,d in ((Y,np.ones(len(Y),dtype='int64')),(Q,ds)):
 P=64*d-U[free]@V[:,:24].T
 B=abs(T[free]@V[:,24:].T)
 D=abs(J[free]@V[:,24:].T)
 assert np.all(D[P==B]==0)
 mask=(D>0)
 B=P-B
 i=np.argmin(B[mask]/D[mask])
 lb=Fraction(int(B[mask][i]),int(D[mask][i]))
 assert np.all(B[mask]*lb.denominator>=D[mask]*lb.numerator)
 print('individual uniform half-width',lb)
assert np.all(G[(~E)&(~np.eye(len(U),dtype=bool))]<=56)
# The same-axis contact cutoff 32 remains safe under arbitrary allowed rotations.
assert np.all(G[(T[:,1,None]==T[None,:,1])&(~np.eye(len(U),dtype=bool))]<=32)
assert Fraction(2,22)*32<8
assert nn-int(locked.sum())==128
print('128 independent intervals [-1/22,1/22] certified')
if len(sys.argv)>2:
 L=np.load(sys.argv[2]).astype('int64')
 endpoints=A['midpoint_endpoints']
 assert np.all(L[endpoints].sum(1)==2*X[M,:24])
 Z=np.setdiff1d(A['deleted_leech_indices'], np.unique(endpoints))
 assert len(Z)==64
 D=L[Z]@U.T
 for sig in (-4,4):
  print('root directions with strictly dominant flexible blocker at axis',sig,
    int(np.count_nonzero(D[:,free &(T[:,1]==sig)].max(1)>D[:,~free &(T[:,1]==sig)].max(1))))
```
