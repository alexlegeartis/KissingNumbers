"""Combine the new algebraic 26D code with 27D across rational tail planes."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import importlib.util
from itertools import permutations, product
import json
from math import gcd,isqrt
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE.parent/'26-27-coupled-rebuild-20261204'))
from native import load

def keys(x):
    return np.ascontiguousarray(x,dtype='<i8').view(f'V{x.shape[1]*8}').ravel()

def primitive(x):
    return x//np.gcd.reduce(np.abs(x),axis=1)[:,None]

def package():
    path=ROOT/'verifications/improved/dim26-ambient-guard-rebuild/verify.py'
    spec=importlib.util.spec_from_file_location('certificate26',path)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m

def get26(m,patch):
    x,f,den=m.read_source()
    with np.load(Path(m.__file__).parent/'data'/patch,allow_pickle=False) as z:
        drop=z['remove']
        y=z['integer_rays']
    return np.r_[np.delete(np.r_[x,f],drop,axis=0),y]

def euler(p):
    u,v,w,x=map(int,p)
    D=u*u+v*v+w*w+x*x
    M=np.array([[u*u+v*v-w*w-x*x,2*(v*w-u*x),2*(v*x+u*w)],
                [2*(v*w+u*x),u*u-v*v+w*w-x*x,2*(w*x-u*v)],
                [2*(v*x-u*w),2*(w*x+u*v),u*u-v*v-w*w+x*x]],dtype='i8')
    assert np.array_equal(M.T@M,D*D*np.eye(3,dtype='i8'))
    return M,D

def initialized(variant):
    global A,AK,CORE,STOCK,CSRC
    s,x,_,_=load(27,None)
    if variant!='pinned':
        names={'head':'d27_head_frame_tie.npz','switch':'d27_midpoint_switch.npz'}
        x=np.load(ROOT/'research/dim27_discrete_20261121/data'/names[variant])['points']
    A=x.astype('i8')
    assert np.all((A*A).sum(1)==128)
    AK=keys(primitive(A))
    k=keys(primitive(s.astype('i8')))
    CORE=np.all(A[:,24:]==0,axis=1)&np.isin(keys(primitive(np.where((A[:,:24]==0).all(1)[:,None],1,A[:,:24]))),k)
    m=package()
    STOCK=[get26(m,p) for p in ('exchange.npz','exchange_201213_a.npz','exchange_201213_b.npz')]
    CSRC=[np.all(a[:,24:]==0,axis=1)&np.isin(keys(primitive(np.where((a[:,:24]==0).all(1)[:,None],1,a[:,:24]))),k) for a in STOCK]

def exact_edges(x,y,xc,yc):
    jj=[];kk=[]
    # Float step is only a conservative screen. The exact decision
    # for every reported edge is an int64 dot and an isqrt threshold.
    mag=max(1,int(np.max(abs(y),initial=0)))
    assert mag*int(abs(x).max(initial=0))*x.shape[1] < 2**63
    yn=[sum(int(v)*int(v) for v in q) for q in y]
    lim=np.array([isqrt(32*n) for n in yn],dtype='i8')
    Y=np.ascontiguousarray(y/np.sqrt(yn_to_double(yn))[:,None],dtype='f')
    for j,k in [(np.flatnonzero(yc),np.flatnonzero(~xc)),
                (np.flatnonzero(~yc),np.arange(len(x)))]:
        if not len(j) or not len(k):continue
        X=np.ascontiguousarray(x[k].astype('f').T)
        for start in range(0,len(j),128):
            I=j[start:start+128]
            u,v=np.where(Y[I]@X>np.sqrt(32.)-1.6e-4)
            r,s=I[u],k[v]
            exact=np.einsum('ij,ij->i',y[r],x[s])>lim[r]
            jj.append(r[exact]);kk.append(s[exact])
    rows=np.concatenate(jj) if jj else np.zeros(0,dtype='i4')
    cols=np.concatenate(kk) if kk else np.zeros(0,dtype='i4')
    return csr_matrix((np.ones(len(rows),'i1'),(rows,cols)),shape=(len(y),len(x)))

def yn_to_double(y):
    return np.array(y,dtype='f8')

def trial(job):
    ix,src,M,D,degree,out=job
    x=STOCK[src]
    y=primitive(np.c_[x[:,:24]*D,x[:,24:]@M[:,:2].T])
    _,ca,cb=np.intersect1d(AK,keys(y),assume_unique=True,return_indices=True)
    ka=np.ones(len(A),bool);ka[ca]=False
    kb=np.ones(len(y),bool);kb[cb]=False
    ai=np.flatnonzero(ka);bi=np.flatnonzero(kb)
    g=exact_edges(A[ai],y[bi],CORE[ai],CSRC[src][bi])
    match=maximum_bipartite_matching(g,perm_type='column')
    winners=np.flatnonzero(match<0).tolist()
    unseen=set(winners)
    rev=np.full(g.shape[1],-1,dtype='i4')
    rev[match[match>=0]]=np.flatnonzero(match>=0)
    for j in winners:
        for i in rev[g.indices[g.indptr[j]:g.indptr[j+1]]]:
            assert i>=0
            if i not in unseen:
                unseen.add(int(i));winners.append(int(i))
    if winners:
        removed=np.unique(ai[g[winners].indices])
        q=np.flatnonzero(np.diff(g.indptr)<=degree)
        np.savez_compressed(out/f'gain_{ix:03d}.npz',remove=removed,integer_rays=y[bi[winners]])
    deg=np.diff(g.indptr)
    take=deg<=degree
    if np.any(take):
        h=g[take]
        np.savez_compressed(out/f'priced_{ix:03d}.npz',donors=y[bi[take]],degree=deg[take],
                            blockers=ai[h.indices],core=CSRC[src][bi[take]])
    return dict(job=ix,source=src,shared=len(ca),exclusive=len(bi),edges=g.nnz,
                gain=int(np.count_nonzero(match<0)),low=int(np.count_nonzero(take)),denominator=D,
                plane=M[:,:2].tolist(),hist=np.bincount(deg).tolist())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--variant',choices=('pinned','head','switch'),default='pinned')
    p.add_argument('--workers',type=int,default=10)
    p.add_argument('--samples',type=int,default=64)
    p.add_argument('--seed',type=int,default=87812)
    p.add_argument('--degree',type=int,default=9)
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    initialized(a.variant)
    rng=np.random.default_rng(a.seed)
    menu=[]
    for perm in permutations(range(3)):
        for f in product([-1,1],repeat=2):
            T=np.eye(3,dtype='i8')[list(perm)]
            T[:,:2]*=f
            menu.append((T,1))
    seen=set()
    jobs=[]
    for M,D in menu:
        for basis in range(3):
            jobs.append((len(jobs),basis,M,D,a.degree,a.output))
    for k in range(a.samples):
        p=rng.integers(-4 if k%2 else -2,5 if k%2 else 3,4)
        if (p==0).all(): p[0]=1
        M,D=euler(p)
        w=gcd(D,int(np.gcd.reduce(M.ravel())))
        D//=w;M//=w
        sig=tuple(M[:,:2].ravel())+(D,)
        if sig in seen:continue
        seen.add(sig)
        jobs.append((len(jobs),k%3,M,D,a.degree,a.output))
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for row in pool.map(trial,jobs):
            print(json.dumps(row),flush=True)

if __name__=='__main__':main()
