"""Transfer an existing integer-ray donor graph to a verified head-switched stock."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix,hstack,vstack
from price import blocks,key,exact


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('alternate',type=Path)
    p.add_argument('bank',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    X=np.load(a.stock)['base'].astype('i2');Y=np.load(a.alternate)['coordinates'].astype('i2');z=np.load(a.bank)
    K, J=key(X),key(Y);keep=np.isin(K,J);new=Y[~np.isin(J,K)];drop=X[~keep]
    out=np.r_[X[keep],new];nd=len(new);assert nd==len(drop)>0 and len(out)==210108
    R=z['donors'];S=z['degree'];J0=z['blockers'];idx=np.r_[0,np.cumsum(S)]
    G=csr_matrix((np.ones(len(J0),'i1'),J0,idx),shape=(len(R),len(X)))
    # Check every archived edge incident to this edit before using its index.
    u,v=G[:,~keep].nonzero();assert all(exact(R[i],drop[j]) for i,j in zip(u,v))
    def primitive(A):
        A=A.astype('i8');return A//np.gcd.reduce(np.abs(A),axis=1)[:,None]
    f=~np.isin(key(primitive(R)),key(primitive(new)))
    old=G[f][:,keep];D=R[f];k=z['kind'][f].copy()
    u,v=blocks(D,new,384);p=csr_matrix((np.ones(len(u),'i1'),(u,v)),shape=(len(D),nd))
    old_score=np.diff(G[f].indptr);changed=(old_score!=np.diff(old.indptr))|(np.diff(p.indptr)>0)
    k[changed]=3;q=hstack([old,p],format='csr');cost=np.diff(q.indptr)
    print(json.dumps(dict(old_donors=len(R),new_donors=len(D),changed=int(changed.sum()),
                          price_zero=int((cost==0).sum()),cheap_changed=int((changed&(cost<=9)).sum()))),flush=True)
    np.savez_compressed(a.output,donors=D,kind=k,degree=cost,blockers=q.indices)
    np.savez_compressed(a.output.with_name(a.output.stem+'_reference.npz'),coordinates=out)


if __name__=='__main__':main()
