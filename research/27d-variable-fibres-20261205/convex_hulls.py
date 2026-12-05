"""Variable-weight bodies in convex hulls of omitted Leech roots."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from scipy.spatial import HalfspaceIntersection,QhullError
from numba import njit

@njit(cache=True)
def nondominated(A):
    okay=np.ones(len(A),dtype=np.bool_)
    for j in range(len(A)):
        for k in range(len(A)):
            if j==k:continue
            large=True
            for z in range(A.shape[1]):
                if A[k,z]<A[j,z]:
                    large=False;break
            if large:
                okay[j]=False
                break
    return okay

def setup(a):
    global X,S,D,DD,OFF,T,I,ST,PROP,T0,OP,OUT
    OUT=a.output
    z=np.load(a.phases);X=z['base'];S=z['shell']
    EQ=~np.any(X[:,24:],axis=1)
    key=lambda Y: np.ascontiguousarray(Y,dtype='i2').view('V48').ravel()
    D=S[~np.isin(key(S),key(X[EQ,:24]))]
    assert len(D)==13248
    DD=np.ascontiguousarray(D.astype('f').T)
    OFF=X[~EQ]
    if a.mixed:
        q=np.load(a.mixed);h=q['base'];t=np.zeros(3);t[int(q['axis'])]=8
        omit=h[q['omit']]
        pm=np.r_[omit,-omit]
        a0=~(np.isin(key(OFF[:,:24]),key(pm))&np.all(abs(OFF[:,24:])==t,axis=1))
        n=q['added']; n=np.r_[n,-n]
        OFF=np.r_[OFF[a0],np.c_[n,np.tile(t,(len(n),1))],np.c_[n,np.tile(-t,(len(n),1))]]
    T,I=np.unique(OFF[:,24:],axis=0,return_inverse=True)
    order=np.argsort(I,kind='stable')
    OP=np.r_[0,np.cumsum(np.bincount(I))]
    ST=np.ascontiguousarray(OFF[order,:24].astype('f').T)
    T0=T/np.sqrt(128)
    PROP=a.family

def inspect(I):
    y=D[I];k=len(y)
    d=y.astype('f')@ST
    C=[]
    for i in range(len(T)):
        v=np.unique(d[:,OP[i]:OP[i+1]].T.astype('i2'),axis=0)
        v=v[nondominated(v)]
        C.append(np.c_[v/128,np.repeat(T0[i:i+1],len(v),axis=0),np.full(len(v),-.5)])
    bodycon=np.c_[np.r_[np.full((1,k),1),-np.eye(k)],np.zeros((k+1,3)),np.r_[-1,np.zeros(k)]]
    H=np.concatenate(C+[bodycon],axis=0)
    inside=np.r_[np.full(k,.12/k),0.,0.,0.]
    assert np.max(H[:,:-1]@inside+H[:,-1])<0
    try:
        vs=HalfspaceIntersection(H,inside).intersections
    except QhullError:
        return None
    physical=np.c_[vs[:,:k]@y/np.sqrt(128),vs[:,k:]]
    sizes=(physical**2).sum(1)
    vs_idx=int(sizes.argmax())
    return float(sizes[vs_idx]),physical[vs_idx],vs[vs_idx],len(H),len(vs)

def call(z):
    index,k,iterations,seed=z
    rng=np.random.default_rng(seed)
    N=DD.shape[1]
    central=DD[:,index]
    nearby=central@DD
    if PROP=='clique':
        group=np.flatnonzero(nearby==64)
    elif PROP=='wide':
        group=np.flatnonzero(nearby>=32)
        group=group[group!=index]
    else:
        group=np.flatnonzero(nearby>=0)
        group=group[group!=index]
    top=0.;best=None;trials=0
    for i in range(iterations):
        first=rng.choice(group)
        around=DD[:,first]@DD[:,group]
        if PROP=='clique':
            subset=group[around==64]
        elif PROP=='wide':
            subset=group[(around>=32)&(around<128)]
        else:
            subset=group[(around>=0)&(around<128)]
        if len(subset)<k-2:continue
        choice=np.r_[index,first,rng.choice(subset,k-2,replace=False)]
        if PROP=='clique' and np.any((D[choice]@D[choice].T)[np.triu_indices(k,1)]!=64):
            continue
        r=inspect(choice)
        trials+=1
        if r is not None and r[0]>top:
            top=r[0];best=(list(map(int,choice)),r[3],r[4])
            if top>.94:
                np.savez_compressed(OUT/f'hull_{seed}.npz',direction=r[1],param=r[2],
                                    owners=D[choice],norm_squared=top)
        if top>1+2e-8: break
    return dict(seed=seed,anchor=int(index),trials=trials,best=float(top),where=best)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--size',type=int,default=3);p.add_argument('--anchors',type=int,default=124)
    p.add_argument('--cliques',type=int,default=32);p.add_argument('--workers',type=int,default=12)
    p.add_argument('--seed',type=int,default=126979)
    p.add_argument('--family',choices=('clique','wide','nonnegative'),default='clique')
    p.add_argument('--mixed',type=Path)
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    setup(a)
    rng=np.random.default_rng(a.seed)
    test=rng.choice(len(D),a.anchors,replace=False)
    jobs=[(int(i),a.size,a.cliques,int(rng.integers(1<<32))) for i in test]
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for record in pool.map(call,jobs):
            print(json.dumps(record),flush=True)
if __name__=='__main__':main()
