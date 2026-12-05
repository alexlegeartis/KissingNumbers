"""A 5-for-4 axial cap seed on the true four-head blocker geometry."""
import argparse
import json
from pathlib import Path
import numpy as np


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path);p.add_argument('spare',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--limit',type=int,default=512);p.add_argument('--latitudes',type=float,nargs='+',default=[5.55,5.8,6,6.12]);a=p.parse_args()
    z=np.load(a.source);w=np.load(a.spare);X=z['base'];J=z['J'];D=w['candidate'][w['cost']==4]
    ishead=((X[:,24:].astype('i4')**2).sum(1)==64)&((X[:,J].astype('i4')**2).sum(1)==64)
    H=X[ishead];hi=np.flatnonzero(ishead);D=D[np.random.default_rng(95231).permutation(len(D))[:a.limit]]
    dot=D.astype('f')@H.astype('f').T
    u,v=np.where(dot>64);assert np.all(np.bincount(u)==4);block=hi[v.reshape(-1,4)]
    assert np.all(X[block,24:]==D[:,None,24:]);assert np.array_equal(X[block,:24].sum(1),2*D[:,:24])
    frame=X[block,:24].astype('f8')/8
    assert np.all(frame@frame.transpose(0,2,1)==np.eye(4))
    rng=np.random.default_rng(1515);T=np.ascontiguousarray(X.astype('f').T);best=10**9;trials=0;n0=0
    allr=[];allmeta=[];allcost=[];B=[]
    for r in a.latitudes:
        beta=2*r-16;alpha=-beta/2+np.sqrt(128-r*r-3*beta*beta/4)
        V=np.concatenate([alpha*frame+beta*D[:,None,:24]/8,
                          np.broadcast_to(r*D[:,None,24:]/8,(len(D),4,3))],axis=2)
        assert np.allclose((V*V).sum(2),128)
        assert np.max(np.einsum('ijk,ik->ij',V,D))<=64+1e-10
        keep=[];scores=[];debts=[]
        for i in range(0,len(V),48):
            Z=V[i:i+48];q=(Z.astype('f').reshape(-1,27)@T).reshape(len(Z),4,len(X))
            n=np.arange(len(Z));y=block[i:i+len(Z)]
            q[n[:,None,None],np.arange(4)[None,:,None],y[:,None,:]]=-128
            blocks=q>64+1e-5;hits=blocks.any(1).sum(1);m=q.max((1,2));flat=q.max(2)
            for h in range(len(Z)):
                debts.append(np.flatnonzero(blocks[h].any(0)))
            keep.extend(hits);scores.extend(m);n0+=int(np.count_nonzero(hits==0))
        charges=np.asarray(keep);score=np.asarray(scores);best=min(best,int(charges.min()));trials+=len(V)
        order=np.lexsort((score,charges))[:min(64,len(charges))]
        for h in order:
            allr.append(np.r_[D[h:h+1],V[h]]);allmeta.append(block[h]);allcost.append(charges[h]);B.append(debts[h])
        print(json.dumps(dict(latitude=r,trials=len(V),free=int(np.count_nonzero(charges==0)),min_actual_price=int(charges.min()),
                              min_worst_dot=float(score.min()/128),min_price_min_worst_dot=float(score[charges==charges.min()].min()/128))),flush=True)
    np.savez_compressed(a.output,donor=np.asarray(allr),drop=np.asarray(allmeta),extra=np.concatenate(B),lengths=[len(v) for v in B],charges=allcost)


if __name__=='__main__':main()
