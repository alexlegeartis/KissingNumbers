"""Price independent signed lifts from all 45 grids with an optional radical stock."""
import argparse
import json
from itertools import product
from pathlib import Path
import numpy as np


def keys(z):
    return np.ascontiguousarray(z,dtype='i2').view(f'V{2*z.shape[-1]}').ravel()


def positive(a,b):
    return ((b==0)&(a>0)) | ((b>0)&((a>=0)|(2*b*b>a*a))) | ((b<0)&(a>0)&(a*a>2*b*b))


def normalize_stock(X, S):
    if 'full' in X.files:
        A,B=X['a'],X['b']
        on=((A[:,24:]==0).all(1)&(B==0).all(1))
        omit=np.flatnonzero(~np.isin(keys(S),keys(A[on,:24])))
        return A[~on],B[~on],omit
    if 'a' in X.files:
        return X['a'],X['b'],X['omit']
    return X['added_integer'],np.zeros_like(X['added_integer']),X['deleted_leech_indices']


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('grid',type=Path)
    parser.add_argument('parent',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--budget',type=int,default=5)
    parser.add_argument('--skip-graph',action='store_true')
    args=parser.parse_args()
    S=np.load(args.stock)['shell']
    X=np.load(args.parent)
    A,B,drop=normalize_stock(X,S)
    carrier=np.load(args.grid)
    Q=carrier['body'].reshape(-1,24)
    E=carrier['owner'][:,np.array([[0,2],[0,3],[1,3],[1,2]])].reshape(-1,2)
    assert np.array_equal(S[E].sum(1),2*Q)
    body,first=np.unique(Q,axis=0,return_index=True)
    owner=E[first]
    tails=np.array([x for x in product((-4,0,4),repeat=3) if np.count_nonzero(x)==2],dtype='i2')
    const=tails@A[:,24:].T-64
    other=tails@B[:,24:].T
    before=np.isin(owner,drop)
    normA=A[:,:24].astype('f').T.copy()
    normB=B[:,:24].astype('f').T.copy()
    nonzero=np.any(B!=0)
    all_body=[]
    all_tail=[]
    all_owner=[]
    ptr=[0];blocker=[]
    for p in range(0,len(body),112):
        Q=body[p:p+112]
        PA=(Q.astype('f')@normA).astype('i2')
        PB=(Q.astype('f')@normB).astype('i2') if nonzero else None
        for t in range(len(tails)):
            m=PA+const[t]
            if nonzero:
                clashes=positive(m.astype('i4'),(PB+other[t]).astype('i4'))
            else:
                clashes=m>0
            c=clashes.sum(1)+(~before[p:p+len(Q)]).sum(1)
            for i in np.flatnonzero(c<=args.budget):
                row=np.r_[Q[i],tails[t]]
                if (A.shape[0]>0) and ((A==row).all(1)&(B==0).all(1)).any():
                    continue
                ids=np.flatnonzero(clashes[i])
                all_body.append(Q[i]);all_tail.append(tails[t]);all_owner.append(owner[p+i])
                blocker.extend(ids.tolist());ptr.append(len(blocker))
    print('candidate body triples',len(body),'fresh low-price signed rows',len(all_body),flush=True)
    if args.skip_graph or not all_body:
        return
    R=np.c_[np.array(all_body),np.array(all_tail)]
    C=np.array(all_owner)
    dots=[]
    A0=A[:,:24].astype('f').T.copy()
    B0=B[:,:24].astype('f').T.copy()
    for i in range(0,len(drop),96):
        P=S[drop[i:i+96]].astype('f')
        a=(P@A0).astype('i4')-64
        if nonzero:
            yes=positive(a,(P@B0).astype('i4'))
        else:
            yes=a>0
        for row in yes:
            dots.append(np.flatnonzero(row).tolist())
    side1=[];side2=[]
    W=R.astype('f').T.copy()
    for p in range(0,len(R),128):
        b=min(p+128,len(R))
        H=R[p:b].astype('f')@W
        u,v=np.where((H>64)&(np.arange(p,b)[:,None]<np.arange(len(R))))
        side1.extend((p+u).tolist());side2.extend(v.tolist())
    args.output.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(args.output/'pool.npz',rays=R,owners=C,base_a=A,base_b=B,drop=drop)
    data=dict(owners=C.tolist(),ptr=ptr,blocker=blocker,old=len(A),edges=[side1,side2],
              drop=drop.tolist(),refund=dots)
    (args.output/'model.json').write_text(json.dumps(data))
    print('peer conflicts',len(side1),flush=True)


if __name__=='__main__':
    main()
