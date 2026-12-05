"""Price an exact union of a movable seam and a quadratic assembly."""
import argparse
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


def primitive(q):
    q=q.astype('i8')
    return q//np.gcd.reduce(np.abs(q),axis=1)[:,None]


def key(q):
    return np.ascontiguousarray(q,dtype='i8').view('V216').ravel()


def compare(r,X,Y):
    norms=(r*r).sum(1)
    U=X.astype('f8')+np.sqrt(2)*Y
    # Values are evaluated only to find pairs in a conservative error band.
    # Near the limit or on its forbidden side, use exact signed arithmetic.
    E=r/np.sqrt(norms)[:,None]
    p,q=np.where(E@U.T>np.sqrt(32.)-2e-6)
    i=[];j=[]
    for a,b in zip(p,q):
        c=int(r[a]@X[b]);d=int(r[a]@Y[b])
        if d>=0:
            pos=c>=0 or 2*d*d>c*c
        else:
            pos=c>0 and c*c>2*d*d
        if not pos:
            continue
        s=c*c+2*d*d-32*int(norms[a]);t=2*c*d
        bad=(s>0) if not t else ((s>=0 or 2*t*t>s*s) if t>0 else (s>0 and s*s>2*t*t))
        if bad:
            i.append(a);j.append(b)
    return i,j


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('assembly',type=Path)
    parser.add_argument('seam',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    stock=np.load(args.stock)['shell']
    A=np.load(args.assembly)
    B=np.load(args.seam)
    E=np.pad(stock,((0,0),(0,3)))
    X=np.r_[np.delete(E,A['omit'],axis=0),A['a']]
    Y=np.r_[np.zeros((196560-len(A['omit']),27),dtype='i2'),A['b']]
    Z=np.r_[np.delete(E,B['omitted'],axis=0),B['fixed_off'],B['rays']]
    commonA=np.zeros(len(X),dtype=bool)
    ids=np.flatnonzero(~np.any(Y,axis=1))
    keysZ=key(primitive(Z))
    keysA=key(primitive(X[ids]))
    commonA[ids]=np.isin(keysA,keysZ)
    commonB=np.isin(keysZ,keysA)
    assert commonA.sum()==commonB.sum()
    P,Q,R=X[~commonA].astype('i8'),Y[~commonA].astype('i8'),Z[~commonB].astype('i8')
    ii=[];jj=[]
    for start in range(0,len(R),128):
        i,j=compare(R[start:start+128],P,Q)
        ii.extend((np.array(i,dtype='i4')+start).tolist());jj.extend(j)
    graph=csr_matrix((np.ones(len(ii),dtype='i1'),(ii,jj)),shape=(len(R),len(P)))
    match=maximum_bipartite_matching(graph,perm_type='column')
    count=len(P)+len(R)+int(commonA.sum())-int((match>=0).sum())
    print('assembly',len(X),'seam',len(Z),'common',int(commonA.sum()),'union optimum',count,flush=True)
    if count<=len(X):
        return
    reverse=np.full(len(P),-1,dtype='i4')
    reverse[match[match>=0]]=np.flatnonzero(match>=0)
    left=set(np.flatnonzero(match<0).tolist());right=set();todo=list(left)
    while todo:
        i=todo.pop()
        for j in graph.indices[graph.indptr[i]:graph.indptr[i+1]]:
            if j!=match[i] and j not in right:
                right.add(j)
                if reverse[j]>=0 and reverse[j] not in left:
                    left.add(int(reverse[j]));todo.append(int(reverse[j]))
    retain1=np.array(sorted(left),dtype='i4')
    retain2=~np.isin(np.arange(len(P)),list(right))
    x=np.r_[X[commonA],P[retain2]]
    y=np.r_[Y[commonA],Q[retain2]]
    r=R[retain1]
    assert len(x)+len(r)==count
    np.savez_compressed(args.output,a=x,b=y,rays=r,count=count)


if __name__=='__main__':
    main()
