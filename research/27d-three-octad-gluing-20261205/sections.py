"""Look for points in full six-dimensional sections with independent octad amplitudes."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
from pathlib import Path
import math
import multiprocessing as mp
import sys
import numpy as np
from scipy.spatial import HalfspaceIntersection, QhullError

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dim27_discrete_20261121'))
from source import checked_archive, load_points
from split import roots_index


def key(a):
    return np.ascontiguousarray(a,dtype='i2').view('V48').ravel()


def bank(z,omitted):
    c=z['centres'].reshape(-1,24)
    f=z['frames'].reshape(-1,8,24)
    ids=roots_index(np.repeat(c,8,axis=0),f.reshape(-1,24),z['shell']).reshape(-1,8,2)
    blank=np.isin(ids,omitted)
    body=[]
    for i,j in combinations(range(8),2):
        for s,t in product((-1,1),repeat=2):
            use=blank[:,i,int(s>0)]&blank[:,j,int(t>0)]
            body.append(c[use]+(s*f[use,i]+t*f[use,j])//2)
    return np.unique(np.concatenate(body),axis=0)


def ranking(C,A):
    M=np.unique(A[:,:24],axis=0,return_index=True)
    mid,ix=M
    tails=A[ix,24:]
    options=np.array([p for p in product((-4,0,4),repeat=3) if np.count_nonzero(p)==2 and
                      next(x for x in p if x)>0])
    cap=64-np.abs(options@tails.T)
    absbody=mid.astype('f').T.copy()
    scores=[]
    for start in range(0,len(C),192):
        u=C[start:start+192].astype('f')@absbody
        scores.extend(np.min([(u>side).sum(1) for side in cap],axis=0).tolist())
    return np.array(scores)


def upper_profile(D):
    # With nonnegative body coefficients, a larger vector dominates any
    # coefficient triple it dominates entrywise for the same literal tail.
    Q=np.unique(D,axis=0)
    out=[]
    for t in np.unique(Q[:,3:],axis=0):
        C=Q[(Q[:,3:]==t).all(1),:3]
        bigger=(C[:,None,:]>=C[None,:,:]).all(2)
        np.fill_diagonal(bigger,False)
        K=C[~bigger.any(0)]
        out.append(np.c_[K,np.tile(t,(len(K),1))])
    return np.concatenate(out)


def bound(G):
    # A hypothetical norm-128 point has a_i in [0,2]. The literal poles
    # additionally impose |t_i| <= 8. Enclose real boxes in dyadic bounds.
    scale=64
    G=G.astype('i8')
    positive=G>0
    negative=G<0
    nonzero=G!=0
    div=np.where(nonzero,G,1)
    regular=np.r_[np.full(3,32,dtype='i8'),np.ones(3,dtype='i8')]
    todo=[(scale*np.r_[0,0,0,-8,-8,-8],scale*np.r_[2,2,2,8,8,8])]
    boxes=0
    while todo:
        lo,hi=todo.pop()
        boxes+=1
        for _ in range(5):
            low=np.where(positive,G*lo,G*hi)
            slack=64*scale-low.sum(1)
            if slack.min()<0:
                break
            top=low+slack[:,None]
            # ceil for a positive coefficient and floor for a negative
            # coefficient enclose the real one-coordinate upper/lower bounds.
            upper=np.min(np.where(positive,-((-top)//div),10000),axis=0)
            lower=np.max(np.where(negative,top//div,-10000),axis=0)
            new_lo=np.maximum(lo,lower)
            new_hi=np.minimum(hi,upper)
            if np.array_equal(new_lo,lo) and np.array_equal(new_hi,hi):
                break
            lo,hi=new_lo,new_hi
        if slack.min()<0 or np.any(lo>hi):
            continue
        mag=np.maximum(np.abs(lo),np.abs(hi))
        if regular@(mag*mag)<128*scale*scale:
            continue
        direction=int(np.argmax((hi-lo)**2*regular))
        if hi[direction]-lo[direction]<=1 or boxes>200000:
            return False,boxes
        mid=(lo[direction]+hi[direction])//2
        upper=hi.copy();upper[direction]=mid
        lower=lo.copy();lower[direction]=mid
        todo.append((lo,upper))
        todo.append((lower,hi))
    return True,boxes


def task(c):
    F=np.array([X[:,j]@c[j].astype('f') for j in TRIO],dtype='i2').T
    G=upper_profile(np.c_[F,T])
    if EXACT:
        return bound(G)
    n=len(G)
    H=np.append(G.astype('f8'),np.full((n,1),-64.),axis=1)
    H=np.r_[H,np.c_[-np.eye(3),np.zeros((3,4))]]
    pivot=np.r_[np.full(3,.01),np.zeros(3)]
    try:
        box=HalfspaceIntersection(H,pivot)
    except QhullError:
        return None
    V=box.intersections
    r=(V*V)@np.r_[np.full(3,32.),np.ones(3)]
    k=np.argmax(r)
    p=V[k]
    return float(r[k]),p,G[abs(G@p-64)<1e-6],c,len(V)


def main():
    global X,T,TRIO,EXACT
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--trials',type=int,default=128)
    p.add_argument('--workers',type=int,default=20)
    p.add_argument('--exact',action='store_true')
    a=p.parse_args()
    stock=np.load(a.stock)
    with checked_archive('d27_certificate.npz') as z:
        old=z['added_integer'][z['midpoint_rows']]
        c=bank(stock,z['deleted_leech_indices'])
    c=c[~np.isin(key(c),key(old[:,:24]))]
    assert np.all((c*c).sum(1)==96)
    cost=ranking(c,old)
    print('fresh bodies with neither old owner retained',len(c),'minimum native-pair price',
          int(cost.min()),flush=True)
    rng=np.random.default_rng(216)
    order=np.lexsort((rng.random(len(c)),cost))
    EXACT=a.exact
    chosen=np.arange(len(c)) if EXACT else np.r_[
        order[:a.trials//2],rng.choice(order[a.trials//2:],a.trials-a.trials//2,replace=False)]
    X0=load_points()
    X=np.ascontiguousarray(X0[:,:24],dtype='f')
    T=X0[:,24:]
    for t in product((-8,0,8),repeat=3):
        if np.count_nonzero(t)==2:
            assert np.any(((X0[:,:24]==0).all(1))&((T==t).all(1)))
    TRIO=stock['trio']
    best=-1.;hist=[]
    a.output.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as E:
        for i,res in zip(chosen,E.map(task,c[chosen])):
            if res is None:
                continue
            if EXACT:
                closed,boxes=res
                hist.append([int(i),int(cost[i]),int(closed),boxes])
                continue
            value,direction,active,body,verts=res
            hist.append([int(i),int(cost[i]),value,verts])
            if value>best:
                best=value
                print('section',int(i),'least native-pair conflicts',int(cost[i]),
                      'maximum squared norm',value,'vertices',verts,flush=True)
                np.savez_compressed(a.output/'best.npz',direction=direction,body=body,
                                    active=active,norm=best,trio=TRIO)
    np.savez_compressed(a.output/'results.npz',history=np.array(hist))
    if EXACT:
        print('exact sections closed',sum(r[2] for r in hist),'of',len(hist),
              'dyadic boxes',sum(r[3] for r in hist),flush=True)
        return
    print('sampled sections with completed numeric vertex scan',len(hist),'max squared norm',best,flush=True)


if __name__=='__main__':
    main()
