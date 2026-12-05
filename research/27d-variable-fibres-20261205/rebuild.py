"""Rebuild one or 32 native projection fibres at independently variable latitudes."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'26-27-coupled-rebuild-20261204'))
from native import load, classify

ROOT2=np.sqrt(128.)

def unit(x):
    return x/np.linalg.norm(x,axis=1,keepdims=True)

def initialize():
    global X,J,K,W,LOC,A,R,T,ACTIVE
    shell,X,_,_=load(27,None)
    J,K,W,_,LOC,_,ACTIVE,_=classify(shell,X)
    A=np.ascontiguousarray(X[:,J].astype('f').T)
    R,T=np.unique(X[:,K],axis=0,return_inverse=True)
    assert np.unique(W.reshape(-1,16),axis=0).shape==(4320,16)

def model(c,w_index,variant):
    P=W[c] if w_index < 0 else W[c,w_index:w_index+1]
    sel=LOC==c
    if w_index>=0:
        sel&=np.all(X[:,J]==P[0],axis=1)
    omitted=np.flatnonzero(sel)
    fixed=~sel
    if variant in ('axial','both'):
        fixed[(X[:,24:].astype('i4')**2).sum(1)==64]=False
    if variant in ('section','both'):
        fixed[(X[:,J]==0).all(1)]=False
    pq=(P.astype('f')@A).max(0).astype('i2')
    qmax=np.full(len(R),-300,dtype='i2')
    np.maximum.at(qmax,T[fixed],pq[fixed])
    use=qmax>=-128
    normals=np.c_[qmax[use]/8,R[use]]/ROOT2
    normals=normals[(normals**2).sum(1)>.25+1e-12]
    body=np.unique(X[omitted][:,K],axis=0)
    assert len(omitted)==len(P)*len(body)
    base=np.c_[np.full(len(body),8),body]/ROOT2
    return P,omitted,fixed,normals,base

def solve(item):
    c,w,seed,variant,extra,attempts,iterations,out=item
    rng=np.random.default_rng(seed)
    P,omitted,fixed,F,B=model(c,w,variant)
    n=len(B)+extra
    if not len(B):return dict(cls=c,slot=w,variant=variant,state='empty')
    assert np.max(B@F.T)<=.5+1e-10
    ii,jj=np.triu_indices(n,1)
    _,sv,V=np.linalg.svd(B[:,1:],full_matrices=True)
    extras=V[(sv>1e-9).sum():]
    loc=np.flatnonzero(~fixed&~np.isin(np.arange(len(X)),omitted))
    best=1.
    bestX=None
    def loss(flat,N,exp,target):
        Z=flat.reshape(n,12)
        scale=np.linalg.norm(Z,axis=1,keepdims=True)
        Y=Z/scale
        q=np.maximum((Y@Y.T)[ii,jj]-.5+target,0.)
        H=np.zeros((n,n));H[ii,jj]=q*(1.+exp*q*q)
        H+=H.T
        f=np.maximum(Y@N.T-.5+target,0.)
        e=np.sum(q*q*(1.+exp/2*q*q))+np.sum(f*f*(1.+exp/2*f*f))
        M=2*(H@Y+(f*(1.+exp*f*f))@N)
        return e,((M-(Y*M).sum(1,keepdims=True)*Y)/scale).ravel()
    for attempt in range(attempts):
        if attempt and attempt%5==1 and bestX is not None:
            S=bestX+rng.normal(0,.022 if attempt%2 else .06,bestX.shape)
        else:
            if len(extras) and attempt%4 in (0,1,3):
                zz=unit(rng.normal(size=(extra,len(extras)))@extras+rng.normal(0,.1,(extra,11)))
            else:
                zz=unit(rng.normal(size=(extra,11)))
            u=rng.choice([.57,.60,.63,.66,.68,.70],size=extra)
            S=np.r_[B,np.c_[u,zz*np.sqrt(1-u[:,None]**2)]]
            if attempt%3!=0:
                S[:len(B),0]*=rng.uniform(.77,.98)
                S[:len(B),1:]+=rng.normal(0,rng.uniform(.025,.11),(len(B),11))
        bound=[(.31,None)]+[(None,None)]*11
        S=unit(S)
        for turn in range(3):
            use=(S@F.T).max(0)>.40-.05*turn
            N=F[use]
            fit=minimize(loss,S.ravel(),args=(N,1600. if attempt%3==0 else 300.,1e-5),jac=True,
                         bounds=bound*n,method='L-BFGS-B',options=dict(maxiter=iterations,gtol=4e-9,ftol=1e-16,maxcor=14))
            S=unit(fit.x.reshape(n,12))
            peakE=np.max(S@F.T)
            peakP=(S@S.T)[ii,jj].max()
            peak=max(peakE,peakP)
            if peak<best:
                best=peak;bestX=S.copy()
                if peak<.533 or attempt==0:
                    np.savez_compressed(out/f'rebuild_{c}_{w}_{variant}_{extra}_{seed}.npz',reduced=S,
                                        j=J,k=K,projections=P,removed=omitted,released=loc,
                                        peer=peakP,exterior=peakE,peak=peak)
            if peak<=.5-2e-8: break
        if best<=.5-2e-8: break
    return dict(cls=c,slot=w,variant=variant,count=len(B),target=n,normals=len(F),
                best=best,fixed=int(fixed.sum()),exterior_release=len(loc),
                seed=seed,latitudes=np.round(bestX[:,0],6).tolist())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--seed',type=int,default=17341)
    p.add_argument('--workers',type=int,default=12)
    p.add_argument('--limit',type=int,default=80)
    p.add_argument('--extra',type=int,default=1)
    p.add_argument('--attempts',type=int,default=10)
    p.add_argument('--iters',type=int,default=450)
    p.add_argument('--scope',choices=('class','point','mixed'),default='mixed')
    p.add_argument('--inactive-first',action='store_true')
    p.add_argument('--variant',choices=('all','axial','section','both'),default='all')
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    initialize()
    rng=np.random.default_rng(a.seed)
    counts=np.bincount(LOC[LOC>=0],minlength=len(W))
    groups=np.r_[rng.permutation(np.flatnonzero((counts%32==0)&(counts>=32*18))),
                 rng.permutation(np.flatnonzero((counts%32==0)&(counts<32*18)))]
    if a.inactive_first: groups=groups[np.argsort(counts[groups],kind='stable')]
    groups=groups[np.isin(groups,ACTIVE)]
    jobs=[]
    for i,c in enumerate(groups[:a.limit]):
        w=-1 if a.scope=='class' or a.scope=='mixed' and i%2==0 else int(rng.integers(32))
        jobs.append((int(c),w,int(rng.integers(1<<32)),a.variant,a.extra,a.attempts,a.iters,a.output))
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for record in pool.map(solve,jobs):
            print(json.dumps(record),flush=True)

if __name__=='__main__':
    main()
