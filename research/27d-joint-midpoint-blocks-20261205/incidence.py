"""Exact local clique bounds for the rational signed and exterior-owner banks."""
import argparse
import json
from pathlib import Path
import numpy as np
from numba import njit,prange


@njit(cache=True)
def seek(g,can,k):
    n=len(can)
    if k==1:return n>=1
    while n>=k:
        n-=1;u=can[n]
        kept=can[:n][g[u,can[:n]]]
        if len(kept)>=k-1 and seek(g,kept,k-1):return True
    return False


@njit(cache=True,parallel=True)
def cap(loc,ptr,values,d,maxk):
    res=np.empty(len(ptr)-1,dtype=np.int16)
    for r in prange(len(res)):
        group=loc[ptr[r]:ptr[r+1]]
        n=len(group)
        g=np.zeros((n,n),dtype=np.bool_)
        for i in range(n):
            u=group[i]
            for j in range(i):
                v=group[j];dot=0
                for k in range(27):dot+=int(values[u,k])*int(values[v,k])
                if dot<=64*int(d[u])*int(d[v]):g[i,j]=True;g[j,i]=True
        degree=np.sum(g,axis=0)
        order=np.argsort(degree)
        val=min(n,maxk)
        while val>1 and not seek(g,order[degree[order]>=val-1],val):val-=1
        res[r]=val
    return res


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('bank',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--ceiling',type=int,default=38);p.add_argument('--external',action='store_true')
    p.add_argument('--max-test',type=int,default=8)
    a=p.parse_args();z=np.load(a.bank)
    den=z['den'];old=z['old'];charge=z['charge'] if 'charge' in z.files else np.full(len(den),-1,dtype='i4')
    ix=np.flatnonzero((np.diff(z['ip'])<=a.ceiling)&((charge<0)|a.external))
    num=z['numerators'][ix] if 'numerators' in z.files else z['body'][ix]*den[ix,None]
    X=np.r_[old,np.c_[num,z['tn'][ix]]].astype('i2');ds=np.r_[np.ones(len(old),'i2'),den[ix]]
    n=len(z['units']);old_ow=z['old_owners'];new_ow=z['owners'][ix]
    ow=np.r_[np.pad(old_ow,((0,0),(0,new_ow.shape[1]-2)),constant_values=-1),new_ow]
    i,j=np.where(ow>=0);root=ow[i,j];lifts=i
    actual=np.unique(charge[ix][charge[ix]>=0]);yi=np.flatnonzero(charge[ix]>=0)
    root=np.r_[root,n+np.searchsorted(actual,charge[ix][yi])];lifts=np.r_[lifts,len(old)+yi]
    rank=np.argsort(root,kind='stable');deg=np.bincount(root,minlength=n+len(actual))
    off=np.r_[0,np.cumsum(deg)];res=cap(lifts[rank],off,X,ds,a.max_test)
    rec=dict(lifts=len(X),maximum_local_pool=int(deg.max()),capped_at=a.max_test,
             old_hist=np.bincount(res[:n],minlength=a.max_test+1).tolist(),
             new_hist=np.bincount(res[n:],minlength=a.max_test+1).tolist(),
             old_over_four=int(np.count_nonzero(res[:n]>4)),new_over_two=int(np.count_nonzero(res[n:]>2)))
    print(json.dumps(rec),flush=True)
    np.savez_compressed(a.output,old_roots=z['units'],outside_roots=actual,degree_capped=res)


if __name__=='__main__':main()
