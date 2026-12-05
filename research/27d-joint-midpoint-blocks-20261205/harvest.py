"""Harvest exact rational rays from imperfect ambient rewire iterates."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


def key(a):return np.ascontiguousarray(a).view(f'V{a.dtype.itemsize*a.shape[1]}').ravel()


def decide(u,v):
    xy=sum(int(x)*int(y) for x,y in zip(u,v))
    return xy>0 and 4*xy*xy>sum(int(x)**2 for x in u)*sum(int(x)**2 for x in v)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('witness',type=Path);p.add_argument('iterates',type=Path)
    p.add_argument('output',type=Path);p.add_argument('--cost',type=int,default=18)
    a=p.parse_args();q=np.load(a.phases);w=np.load(a.witness)
    old=q['base'].astype('i2');H=np.r_[old[~np.isin(key(old),key(w['remove'].astype('i2')))],w['add']].astype('i2')
    HF=H.astype('f')/np.float32(np.sqrt(128.));T=np.ascontiguousarray(HF.T)
    P=[];n_early=0
    for f in sorted(a.iterates.glob('fit*.npz')):
        z=np.load(f);x=z['x'];move=z['release'];m=int(z['num_add'])
        keep=np.r_[np.ones(m,bool),np.linalg.norm(x[m:]-H[move]/np.sqrt(128.),axis=1)>.00002]
        needle=np.rint(x[keep]*5100000.).astype('i4')
        g=np.gcd.reduce(np.abs(needle),axis=1);needle//=g[:,None]
        P.append(needle);n_early+=len(needle)
    X=np.unique(np.concatenate(P),axis=0);norm=np.linalg.norm(X.astype('f8'),axis=1)
    Z=(X/norm[:,None]).astype('f')
    keep=[];records=[]
    for k in range(0,len(X),48):
        cur=k+np.arange(len(X[k:k+48]));i,j=np.where(Z[cur]@T>.499996)
        x,y=X[i+k],H[j];val=np.einsum('ij,ij->i',x.astype('f8'),y.astype('f8'))/norm[i+k]/np.sqrt(128.)
        cp=val>.500000000001
        for r in np.flatnonzero(abs(val-.5)<=1.00001e-12):cp[r]=decide(x[r],y[r])
        i,j=i[cp],j[cp];count=np.bincount(i,minlength=len(cur));take=np.flatnonzero(count<=a.cost)
        off=np.r_[0,np.cumsum(count)]
        for r in take:
            keep.append(cur[r]);records.append(j[off[r]:off[r+1]])
    V=X[keep];count=np.array([len(j) for j in records]);edge=np.concatenate(records) if len(records) else np.empty(0,'i4')
    g=csr_matrix((np.ones(len(edge),'i1'),edge,np.r_[0,np.cumsum(count)]),shape=(len(count),len(H)))
    match=maximum_bipartite_matching(g,perm_type='column')
    valid=np.flatnonzero(match>=0)
    assert len(np.unique(match[valid]))==len(valid)
    assert all(decide(V[i],H[match[i]]) for i in valid)
    np.savez_compressed(a.output,donor=V,cost=count,edge=edge,matching=match)
    print(json.dumps(dict(incoming=n_early,distinct=len(X),priced=len(V),edges=len(edge),covered=len(valid),
                          zero=int(np.count_nonzero(count==0)),unmatched=len(V)-len(valid))),flush=True)


if __name__=='__main__':main()
