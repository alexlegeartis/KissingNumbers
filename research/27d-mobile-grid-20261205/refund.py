"""Take the exact maximum union with every equatorial Leech root."""
import argparse
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from pointwise import positive,normalize_stock


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('parent',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    stock=np.load(args.stock)['shell']
    Z=np.load(args.parent)
    A,B,drop=normalize_stock(Z,stock)
    x=[];y=[]
    a=np.ascontiguousarray(A[:,:24].T,dtype='f')
    b=np.ascontiguousarray(B[:,:24].T,dtype='f')
    for start in range(0,len(drop),96):
        p=stock[drop[start:start+96]].astype('f')
        u,v=np.where(positive((p@a).astype('i4')-64,(p@b).astype('i4')))
        x.extend((start+u).tolist());y.extend(v.tolist())
    c=csr_matrix((np.ones(len(x),dtype='i1'),(x,y)),shape=(len(drop),len(A)))
    m=maximum_bipartite_matching(c,perm_type='column')
    reverse=np.full(len(A),-1,dtype='i4')
    reverse[m[m>=0]]=np.flatnonzero(m>=0)
    left=set(np.flatnonzero(m<0).tolist());right=set();todo=list(left)
    while todo:
        i=todo.pop()
        for j in c.indices[c.indptr[i]:c.indptr[i+1]]:
            if j==m[i] or j in right:
                continue
            right.add(j);k=reverse[j]
            if k>=0 and k not in left:
                left.add(int(k));todo.append(int(k))
    retained=np.flatnonzero(~np.isin(np.arange(len(A)),list(right)))
    omit=drop[~np.isin(np.arange(len(drop)),list(left))]
    count=196560-len(omit)+len(retained)
    assert count==196560+len(A)-np.count_nonzero(m>=0)
    print('refund',len(left),'off-equator deletions',len(right),'count',count,flush=True)
    np.savez_compressed(args.output,a=A[retained],b=B[retained],omit=omit,count=count,
                        owners=np.empty((0,2),dtype='i4'),radicand=2)


if __name__=='__main__':
    main()
