"""Spend fewer representatives where a crowded graft has the most pressure."""
import argparse
import json
from pathlib import Path
import numpy as np
from settle import floor


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('fit',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--loss',type=int,default=76);p.add_argument('--minimum',type=int,default=30);a=p.parse_args()
    D=dict(np.load(a.stock));Z=dict(np.load(a.fit));F=floor(D,Z).astype('f8');F/=np.linalg.norm(F,axis=1,keepdims=True)
    G=Z['orbit'];R=Z['xyz'][:len(Z['xyz'])//len(G)];n=len(R);Fx=np.ascontiguousarray(F.astype('f').T);base=np.zeros(n);N=np.zeros(n)
    for i in range(0,n,48):
        X=R[i:i+48].astype('f')@Fx;v=np.maximum(0,(X-.49999));base[i:i+len(X)]=(v*v).sum(1);N[i:i+len(X)]=v.max(1)
    P=(R[None,:,:]*G[:,None,:])@R.T;np.fill_diagonal(P[0],0);V=np.maximum(0,P.max(0)-.5)**2
    sz=Z['sizes'].copy();j=np.repeat(np.arange(len(sz)),sz);keep=np.ones(n,bool)
    for h in range(a.loss):
        hot=5*base+V.sum(1);off=~keep|(sz[j]<=a.minimum);hot[off]=-1.
        if hot.max()<0:break
        k=int(hot.argmax());keep[k]=False;V[k]=0.;V[:,k]=0.;sz[j[k]]-=1
    Z.update(xyz=(R[keep][None,:,:]*G[:,None,:]).reshape(-1,27),sizes=sz)
    np.savez_compressed(a.output,**Z);print(json.dumps(dict(old=n*len(G),new=int(keep.sum())*len(G),sites=sz.tolist(),drop=np.flatnonzero(~keep).tolist())),flush=True)


if __name__=='__main__':main()
