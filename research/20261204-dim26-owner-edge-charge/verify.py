import hashlib, pathlib, sys
from collections import Counter, defaultdict
import numpy as np
def load(path,h):
    assert hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()==h
    return np.load(path)
A=load(sys.argv[1],"35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec")
B=load(sys.argv[2],"8b704bb49503e3a4f6ad6b567690a7a2a9abfb30600f453313eb0510e6d29a94")
def mid(J):
    C={}
    for i,e in zip(J["midpoint_rows"],J["midpoint_endpoints"],strict=True):
        v=J["added_integer"][i].astype(np.int64)
        x=tuple(v[:24]); e=tuple(sorted(map(int,e)))
        w,d=C.setdefault(x,(v,e));assert e==d
        assert np.array_equal(v[24:],w[24:]) or np.array_equal(v[24:],-w[24:])
    return C
P,T=mid(A),mid(B)
assert len(P)==4416 and len(T)==13248 and P.keys()<=T.keys()
m=np.ones(len(A["added_integer"]),dtype=bool)
m[A["midpoint_rows"]]=False
H=np.vstack([A["added_integer"][m],A["fraction_numerators"]]).astype(np.int64)
D=np.r_[np.ones(int(m.sum()),dtype=np.int64),A["fraction_denominators"]]
assert len(H)==300 and np.max(np.abs(H))<2**45 and np.min(D)>0
assert all(abs(i)<=8 for x in T for i in x)
Pkeys=list(P)
G=np.array(Pkeys,dtype=np.float32)
c0=np.array([P[x][0][24]*P[x][0][25]>0 for x in Pkeys])
C=[x for x in T if x not in P]
S=[];C0=set()
u,v=4*(H[:,24]+H[:,25]),4*(H[:,24]-H[:,25])
allow=np.maximum(abs(u),abs(v))
for j in range(0,len(C),128):
    stock=C[j:j+128]
    F=np.array(stock,dtype=np.int64)
    room=64*D-F@H[:,:24].T
    valid=np.all(room>=allow,axis=1)
    K=F.astype(np.float32)@G.T
    for i,x in enumerate(stock):
        if not valid[i]:continue
        row=K[i]
        if (row[c0]>32).sum()==(row[~c0]>32).sum()==8:
            S.append(x); C0.update(Pkeys[j] for j in np.flatnonzero(row>32))
assert len(S)==128 and len(C0)==256
oldDeleted=set(map(int,A["deleted_leech_indices"]))
oldEndpoints={z for w,e in P.values() for z in e}
prepaid=oldDeleted-oldEndpoints
assert oldEndpoints<=oldDeleted and len(oldEndpoints)==4416 and len(prepaid)==64
assert not prepaid.intersection(z for x in S for z in T[x][1])
assert not oldEndpoints.intersection(z for x in S for z in T[x][1])
assert Counter(z for w,e in T.values() for z in e).most_common(1)[0][1]==2
def dot(x,y):return sum(int(a)*int(b) for a,b in zip(x,y))
def owner(stock,body):
    M=defaultdict(list)
    for x in sorted(stock):
        for j in body[x][1]:M[j].append(x)
    E=[tuple(v) for v in M.values() if len(v)==2]
    assert all(dot(x,y)==64 for x,y in E)
    return E
old=owner(C0,P); new=owner(S,T)
assert len(old)==256 and len(new)==128
L=[]
for a,b in new:
    out=[]
    for q,(i,j) in enumerate(old):
        c=min(32,64-dot(a,i),64-dot(b,j))
        s=min(32,64-dot(a,j),64-dot(b,i))
        if min(c,s)<0 or c*c+s*s<1024:out.append(q)
    L.append(out)
assert all(len(p)==24 for p in L)
owner_by_old={}
def augment(i,seen):
    for k in L[i]:
        if k in seen:continue
        seen.add(k)
        if k not in owner_by_old or augment(owner_by_old[k],seen):
            owner_by_old[k]=i
            return True
    return False
assert all(augment(i,set()) for i in range(len(new)))
assert 196560-64+300+4416==201212
print('128 individual owner edges exactly charged; no gain in the close bank')
