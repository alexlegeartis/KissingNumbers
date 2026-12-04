import hashlib, pathlib, sys
from collections import Counter
import numpy as np
def load(path,h):
    assert hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()==h
    return np.load(path)
A=load(sys.argv[1],"35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec")
B=load(sys.argv[2],"8b704bb49503e3a4f6ad6b567690a7a2a9abfb30600f453313eb0510e6d29a94")
def mids(I):
    d={}
    for i,ends in zip(I["midpoint_rows"],I["midpoint_endpoints"],strict=True):
        v=I["added_integer"][i]
        k=tuple(map(int,v[:24]))
        w,e=d.setdefault(k,(v.copy(),tuple(map(int,ends))))
        if not (v==w).all():
            assert np.array_equal(v[24:],-w[24:])
            assert set(map(int,ends))==set(e)
    return d
P,T=mids(A),mids(B)
assert len(P)==4416 and len(T)==13248 and P.keys()<=T.keys()
vA=np.array([v[:24] for v,e in P.values()],dtype=np.float32)
c0=np.array([v[24]*v[25]>0 for v,e in P.values()])
C=[(tuple(map(int,v[:24])),e) for v,e in T.values() if tuple(map(int,v[:24])) not in P]
assert len(C)==8832 and np.max(np.abs(vA))<=8 and max(abs(i) for v,e in C for i in v)<=8
Q=[]
for off in range(0,len(C),128):
    stock=C[off:off+128]
    H=np.array([x for x,e in stock],dtype=np.float32)@vA.T
    for (x,e),row in zip(stock,H):
        p,q=min(32,64-int(max(row[c0]))),min(32,64-int(max(row[~c0])))
        if min(p,q)<0 or p*p+q*q<1024: continue
        assert (p,q) in [(16,32),(32,16)]
        g=int((p,q)==(16,32))
        for s in [-1,1]:
            Q.append((x,e,g,s))
assert len(Q)==256
m=set(map(int,A["midpoint_rows"]))
G=[(tuple(map(int,v)),1) for i,v in enumerate(A["added_integer"]) if i not in m]
G+= [(tuple(map(int,v)),int(d)) for v,d in zip(A["fraction_numerators"],A["fraction_denominators"],strict=True)]
assert len(G)==300 and min(d for v,d in G)>0
E={j for v,e in P.values() for j in e}
m=list(map(int,A["deleted_leech_indices"]))
assert E<=set(m)
R=[j for j in m if j not in E]
assert len(E)==4416 and len(R)==64
# Source Leech shell in lexicographic raw coordinates.
Z=[]
for i in range(24):
    for j in range(i+1,24):
        for a in [-8,8]:
            for b in [-8,8]:
                x=[0]*24; x[i]=a; x[j]=b; Z.append(tuple(x))
G24=[sum(1<<((s+k)%23) for k in [0,2,4,5,6,10,11])|(1<<23) for s in range(12)]
for v in range(4096):
    w=0
    for i in range(12):
        if (v>>i)&1:w^=G24[i]
    base=[2 if (w>>i)&1 else -2 for i in range(24)]
    for i in range(24):
        x=base.copy(); x[i]*=-3; Z.append(tuple(x))
    if w.bit_count()==8:
        ks=[i for i in range(24) if (w>>i)&1]
        for s in range(256):
            if s.bit_count()%2:continue
            x=[0]*24
            for j,i in enumerate(ks):x[i]=-4 if (s>>j)&1 else 4
            Z.append(tuple(x))
Z.sort()
assert len(Z)==196560
def dot(x,y):return sum(a*b for a,b in zip(x,y))
for v,e in list(P.values())+[(x,e) for x,e,g,s in Q]:
    for j in e:assert dot(v[:24],Z[j])==96
    assert tuple(map(lambda z: 2*int(z),v[:24]))==tuple(a+b for a,b in zip(Z[e[0]],Z[e[1]]))
cost=list(map(int,pathlib.Path(__file__).with_name("charges.txt").read_text().split()))
assert len(cost)==320 and (G or Q)
bins={}
for i,c in enumerate(cost):
    assert c!=0
    if i>=256:
        assert c<0 and dot(G[-c-1][0][:24], Z[R[i-256]])>64*G[-c-1][1]
    else:
        v,e,g,s=Q[i]
        assert not set(e)&E
        if c>0:
            assert c-1 in e and c-1 not in m
        else:
            w,d=G[-c-1]
            room=64*d-dot(v,w[:24])
            x,y=4*s,4*s*(-1 if g else 1)
            U=x*w[24]+y*w[25]
            V=abs(-y*w[24]+x*w[25])
            z=2*room+V
            assert (2*U>z if U<=0 else z<0 or 3*U*U>z*z)
    bins.setdefault(c,[]).append(i)
for members in bins.values():
    for k,i in enumerate(members):
        assert i<256 or all(j<256 for j in members[:k])
        for j in members[:k]:
            if i>=256: assert R[i-256] in Q[j][1]
            else: assert j<256 and Q[i][2:]==Q[j][2:] and dot(Q[i][0],Q[j][0])==64
assert Counter(map(len,bins.values()))=={1:23,2:129,3:13}
assert 196560-4480+8832+300==201212
print("Exact signed-sector charge certificate replayed, no gain in the stated class")
