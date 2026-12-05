"""Replace intact contacting Leech cliques by larger convex-body tail codes."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'26-27-coupled-rebuild-20261204'))
from native import load

def setup():
    global X,EQ,OFF,AT,FB,FT
    _,X,_,_=load(27,None)
    ids=np.flatnonzero(np.any(X[:,24:]!=0,axis=1))
    EQ=np.setdiff1d(np.arange(len(X)),ids)
    OFF=X[ids].astype('i2')
    AT=np.ascontiguousarray(X[EQ,:24].astype('f').T)
    FB=np.ascontiguousarray(OFF[:,:24].astype('f').T)
    FT=OFF[:,24:].astype('f')/np.sqrt(128.)

def job(payload):
    si,k,attempts,iterations,ns,seed,out=payload
    rng=np.random.default_rng(seed)
    N0=AT.shape[1];t=AT[:,si]
    li=np.flatnonzero(t@AT==64)
    local=AT[:,li].T
    dot=local@local.T if k>=3 else None
    samples=[]
    for run in range(ns):
        sel=[int(rng.integers(len(li)))]
        for _ in range(k-2):
            choices=np.flatnonzero((dot[sel]==64).all(0))
            if not len(choices):break
            sel.append(int(rng.choice(choices)))
        if len(sel)==k-1:
            samples.append(tuple(np.sort(np.r_[si,li[sel]])))
    pi,pj=np.triu_indices(k+1,1)
    G=.5*(np.eye(k)+1)
    B=np.eye(k+3);B[:k,:k]=G
    II=np.linalg.inv(B)
    best=1.
    found=None
    for s in set(samples):
        v=AT[:,list(s)].T
        assert np.allclose(v@v.T,128*G,rtol=0.,atol=.000001)
        F0=np.c_[(v@FB).T/128.,FT].astype('f8')
        F0=np.unique(F0,axis=0)
        n0=((F0@II)*F0).sum(1)
        F=np.r_[F0[n0>.25+1e-12],np.r_[np.full(k,.5),0.,0.,0.][None,:]]
        def scale(z):
            return np.sqrt(np.einsum('ij,ij->i',z@B,z))[:,None]
        def energy(flat,M,eta,margin):
            z=flat.reshape(k+1,k+3)
            S=scale(z);Y=z/S;V=Y@B
            h=np.maximum((Y@V.T)[pi,pj]-.5+margin,0.)
            f=np.maximum(Y@M.T-.5+margin,0.)
            H=np.zeros((k+1,k+1))
            H[pi,pj]=h*(1.+eta*h*h)
            H+=H.T
            F2=(f*(1.+eta*f*f))@M
            grad=2*(H@V+F2)
            val=(h*h*(1+eta*.5*h*h)).sum()+(f*f*(1+eta*.5*f*f)).sum()
            return val,((grad-(grad*Y).sum(1,keepdims=True)*V)/S).ravel()
        prev=None;localbest=1.
        for run in range(attempts):
            if run%4==3 and prev is not None:
                S=prev+rng.normal(0,.045,prev.shape);S[:,:k]=np.maximum(S[:,:k],0.)
            elif run%4<2:
                C=np.eye(k)*.57+.20/k
                h=np.r_[C,np.full((1,k),rng.uniform(.5,.8)/k)]
                u=rng.normal(size=(k+1,3));u/=np.linalg.norm(u,axis=1,keepdims=True)
                S=np.c_[h,u*rng.uniform(.36,.8,(len(h),1))]
            else:
                h=rng.dirichlet(np.full(k,1.3),size=k+1)*rng.uniform(.68,1.,(k+1,1))
                u=rng.normal(size=(k+1,3));u/=np.linalg.norm(u,axis=1,keepdims=True)
                S=np.c_[h,u*rng.uniform(.42,.86,(len(h),1))]
            S=S/scale(S)
            for turn in range(2):
                use=(S@F.T).max(0)>.40-.05*turn
                M=F[use]
                op=minimize(energy,S.ravel(),args=(M,1400. if run%2 else 200.,.00005),jac=True,
                            bounds=([(0.,None)]*k+[(None,None)]*3)*(k+1),method='L-BFGS-B',
                            options=dict(maxiter=iterations,ftol=3e-16,gtol=2e-8,maxcor=14))
                S=op.x.reshape(k+1,k+3);S=S/scale(S)
                pe=(S@F.T).max();pt=(S@B@S.T)[pi,pj].max()
                peak=max(pe,pt)
                if peak<localbest:
                    localbest=peak;prev=S.copy()
                if peak<best:
                    best=peak
                    found=(list(map(int,s)),float(pe),float(pt))
                    if best<.545:
                        new=np.c_[S[:,:k]@v/np.sqrt(128.),S[:,k:]]
                        np.savez_compressed(out/f'relay{k}_{si}_{seed}.npz',new=new,drop=EQ[list(s)],
                                            peak=peak,parents=EQ[list(s)])
                if best<.5-2e-8: break
            if best<.5-2e-8: break
        if best<.5-2e-8:break
    return dict(anchor=si,size=k,distinct=len(set(samples)),best=float(best),where=found)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path);p.add_argument('--size',type=int,default=3)
    p.add_argument('--anchors',type=int,default=48);p.add_argument('--cliques',type=int,default=24)
    p.add_argument('--workers',type=int,default=12);p.add_argument('--attempts',type=int,default=6)
    p.add_argument('--iters',type=int,default=220);p.add_argument('--seed',type=int,default=61629)
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    setup()
    rng=np.random.default_rng(a.seed)
    samp=rng.choice(len(EQ),a.anchors,replace=False)
    jobs=[(int(i),a.size,a.attempts,a.iters,a.cliques,int(rng.integers(1<<32)),a.output) for i in samp]
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for record in pool.map(job,jobs):
            print(json.dumps(record),flush=True)

if __name__=='__main__':main()
