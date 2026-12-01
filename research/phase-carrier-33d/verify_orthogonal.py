from itertools import combinations
from collections import Counter
import numpy as np

G0=[1324400769,614502530,1214288004,508579976,1821397136,4197499040,
    2864709824,3529539840,2120274432,3093304320,3623933952,3428868096,
    518062080,2998009856,1953759232,3638034432,4278190080]
assert all(x.bit_count()%2==0 for x in G0)
C=[0]
for g in G0:
    C += [g^x for x in C]
assert len(set(C))==2**17 and min(x.bit_count() for x in C[1:])==8

def quotient_radius(I):
    G=G0[:]
    for i in I:
        k=next(j for j,x in enumerate(G) if x>>i&1)
        a=G.pop(k)
        G=[x^(a if x>>i&1 else 0) for x in G]
    B={}
    for x in G:
        while x:
            j=x.bit_length()-1
            if j not in B:
                B[j]=x
                break
            x^=B[j]
    assert len(B)==13
    rest=[i for i in range(32) if i not in I and i not in B]
    assert len(rest)==15
    basis=sorted(B.items(),reverse=True)
    def sig(x):
        for i,g in basis:
            if x>>i&1:x^=g
        return sum(((x>>i)&1)<<j for j,i in enumerate(rest))
    d=np.full(1<<15,100,dtype=np.int16)
    d[0]=0
    ids=np.arange(len(d),dtype=np.int32)
    for j in range(32):
        if j not in I:
            d=np.minimum(d,d[ids^sig(1<<j)]+1)
    return d



F = quotient_radius((0,1,2,5))
assert int(F.max()) == 7
D = list(map(int, np.flatnonzero(F==7)))
assert len(D)==64
mult = Counter(a^b for a,b in combinations(D,2))
A = sorted(h for h,m in mult.items() if m>=2 and F[h]==6)
assert len(A)==10
def legal(S):
  deg=Counter()
  for a,b in combinations(S,2):
    d=int(F[a^b])
    if d<4:return False
    if d==4:
      deg[a]+=1;deg[b]+=1
      if max(deg[a],deg[b])>1:return False
  return True
assert not any(legal(s) for s in combinations(A,7))
assert any(legal(s) for s in combinations(A,6))
core=set(D)
while core:
  nxt={a for a in core if sum(F[a^b]==6 for b in core)>=6}
  assert nxt!=core
  core=nxt
print("64 far syndromes, no eight admissible far syndromes; ten overlap candidates, maximum six")
