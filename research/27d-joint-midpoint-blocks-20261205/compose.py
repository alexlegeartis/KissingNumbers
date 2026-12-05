"""Compose disjoint transported neutral blocks and audit their incidences."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import numpy as np


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('transport',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();z=np.load(a.transport)
    donor,U,R,v,O,A,D=[z[k] for k in ('donor','starts','removals','owners','old','old_owners','units')]
    X=donor.astype('i8')
    clash=X@X.T>64
    M=np.zeros((len(U),len(U)),bool)
    for i,j in combinations(range(len(U)),2):
        M[i,j]=M[j,i]=(not np.intersect1d(R[i],R[j]).size and not clash[np.ix_(U[i],U[j])].any())
    raw=[];best=None
    for k in range(len(U)+1):
        count=0
        for w in combinations(range(len(U)),k):
            u,f=np.triu_indices(len(w),1);key=np.array(w,dtype='i4')
            if not M[key[u],key[f]].all():continue
            count+=1;best=key
        raw.append(count)
    remove=R[best].ravel();add=U[best].ravel();keep=np.ones(len(O),bool);keep[remove]=False
    assert len(np.unique(remove))==len(np.unique(add))==len(remove)
    assert np.all(np.bincount(np.r_[A[keep],v[add]].ravel())==4)
    np.savez_compressed(a.output,remove=O[remove],add=donor[add],owners=D[v[add]])
    print(json.dumps(dict(modules=len(U),composable=raw,best=best.tolist(),exchange=len(remove),
                          touched=int(len(np.unique(v[add]))))),flush=True)


if __name__=='__main__':main()
