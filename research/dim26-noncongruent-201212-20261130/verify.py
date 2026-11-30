#!/usr/bin/env python3
"""Verify the 26D patch and its exact contact-count difference."""
import hashlib
import itertools as it
import json
from pathlib import Path
import sys
import numpy as np

assert __debug__ and len(sys.argv)==3
here=Path(__file__).resolve().parent
def pinned(file, blob):
    data=Path(file).read_bytes()
    assert hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest()==blob
    return np.load(file,allow_pickle=False)
old=pinned(sys.argv[1],"4f64c0f3927c694d1a586caf7bbc1a3fdf86f409")
donor=pinned(sys.argv[2],"2f5a163b2a0a8320864493fc510c6ceb43658076")

def leech():
    # Extended cyclic Golay [24,12,8], with parity on coordinate 23.
    masks=[0]
    for j in range(12):
        g=(1<<23)|sum(1<<((k+j)%23) for k in (0,2,4,5,6,10,11))
        masks.extend([m^g for m in masks])
    blocks=[]
    for i,j in it.combinations(range(24),2):
        for a,b in it.product((-8,8),repeat=2):
            r=np.zeros((1,24),np.int16)
            r[0,i]=a;r[0,j]=b;blocks.append(r)
    ev=np.array([u for u in it.product((-4,4),repeat=8) if np.count_nonzero(np.array(u)<0)%2==0])
    for m in masks:
        if m.bit_count()==8:
            z=np.zeros((128,24),np.int16)
            z[:,[i for i in range(24) if (m>>i)&1]]=ev
            blocks.append(z)
        q=np.array([2 if (m>>i)&1 else -2 for i in range(24)],np.int16)
        t=np.broadcast_to(q[None,:],(24,24)).copy()
        ii=np.arange(24);t[ii,ii]*=-3;blocks.append(t)
    S=np.concatenate(blocks)
    S=S[np.lexsort(S.T[::-1])]
    assert S.shape==(196560,24)
    assert np.all((S.astype(np.int32)**2).sum(1)==128)
    assert np.all(np.any(S[1:]!=S[:-1],axis=1))
    return S.astype(np.int64)

T=json.loads((here/"witness.json").read_text())
drop=T["remove"];w=T["add"]; R=old["added_integer"].astype(np.int64)
U=donor["added_integer"].astype(np.int64)
D=old["fraction_denominators"].astype(np.int64)
M=old["fraction_numerators"].astype(np.int64)
assert len(drop)==len(set(drop))==132 and len(w)==132
assert not set(drop)&set(map(int,old["midpoint_rows"]))
assert not {i for i,_,_ in w}&set(map(int,donor["midpoint_rows"]))
A=R[[i for i in range(len(R)) if i not in set(drop)]]
W=np.array([list(U[i,:24])+[a,b] for i,a,b in w],dtype=np.int64)
assert all(U[i,24]==0 and a==-U[i,25] and b==U[i,26] for i,a,b in w)
assert np.all((W*W).sum(1)==128)
assert len(set(map(tuple,W)))==len(W)
assert len(set(map(tuple,W))-set(map(tuple,R)))==64
S=leech()
gone=old["deleted_leech_indices"].astype(np.int64)
assert len(set(map(int,gone)))==4480
paid={int(i) for i in gone if np.any(M[:,:24]@S[i]>64*D)}
assert paid==set(T["held_fraction_blockers"]) and len(paid)==64
assert paid|set(map(int,old["midpoint_endpoints"].ravel()))==set(map(int,gone))
E=np.delete(S,gone,axis=0)
E=np.c_[E,np.zeros((len(E),2),dtype=np.int64)]
C=np.r_[E,A]
assert len(C)+len(W)+len(M)==201212

# Existing pairs in C and the rational family belong to the pinned old code.
# Verify every changed pair by exact integer comparisons.
for B in np.array_split(C,128):
    assert np.max(W@B.T,initial=-129)<=64
P=W@W.T
assert np.max(P[np.triu_indices(len(W),1)],initial=-129)<=64
assert np.all(W@M.T<=64*D)
def contact_count(J):
    # Contact product 64 in raw norm-128 coordinates. Rational rows carry denominator D.
    n=sum(int(np.count_nonzero(J@c.T==64)) for c in np.array_split(C,128))
    t=J@J.T
    return n+int(np.count_nonzero(t[np.triu_indices(len(J),1)]==64))+int(np.count_nonzero(J@M.T==64*D))
counts=(contact_count(R[drop]),contact_count(W))
assert counts==(56576,57216)
print("PASS: 201212 legal sites; changed-row contact counts",counts,"difference",counts[1]-counts[0])
