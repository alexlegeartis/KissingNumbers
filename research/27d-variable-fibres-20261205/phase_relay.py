"""Reassign paired midpoint radii, chord positions, and tail orientations together."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np
from numba import njit
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dim27_discrete_20261121'))
from source import checked_archive

SQ128=np.sqrt(128.)

def keys(x):
    return np.ascontiguousarray(x,dtype='i2').view(f'V{2*x.shape[1]}').ravel()

def initialize(a):
    global X,M,TP,G,CORE,S,OP,OQ,C,CB,CT,CQ,S0,PAR,INITIAL
    z=np.load(a.phases)
    X=z['base'];S=z['shell'];M=z['body'];TP=z['tail']/SQ128
    G=X[z['guards']]/SQ128
    C=z['comp56']
    CORE=M/SQ128
    E=np.load(a.donors)
    CB=E['body']
    CT=E['tails']/SQ128
    S0=np.load(a.edge_shell)['L'] if a.edge_shell else S
    ep=E['edge']
    assert np.array_equal(S0[ep].sum(1),2*CB)
    CQ=(S0[ep[:,0]].astype('f8')-S0[ep[:,1]])/(2*np.sqrt(32.))
    with checked_archive('d27_certificate.npz') as t:
        mids=t['added_integer'][t['midpoint_rows'],:24]
        pair=t['midpoint_endpoints']
    assert np.array_equal(S[pair].sum(1),2*mids)
    _,i,j=np.intersect1d(keys(M),keys(mids),return_indices=True)
    assert len(i)==len(M) and len(np.unique(i))==len(M)
    PAR=np.zeros((len(M),2),dtype=pair.dtype); PAR[i]=pair[j]
    OP=M.astype('f8')/np.sqrt(96.)
    OQ=(S[PAR[:,0]].astype('f8')-S[PAR[:,1]])/(2*np.sqrt(32.))
    act=np.c_[np.full(len(M),np.pi/6),np.zeros(len(M)),TP*2]
    INITIAL=act
    assert np.allclose((OP*OQ).sum(1),0) and np.allclose((OQ*OQ).sum(1),1)
    assert np.allclose((CQ*CQ).sum(1),1) and np.allclose((CQ*CB).sum(1),0)

def mapped(F,P,Q):
    theta,psi=F[:,0],F[:,1]
    d=F[:,2:];t=(np.sin(theta)/np.linalg.norm(d,axis=1))[:,None]*d
    u=(np.cos(theta)*np.cos(psi))[:,None]*P+(np.cos(theta)*np.sin(psi))[:,None]*Q
    return u,t

def pack(A,B):
    plus=np.c_[A,B]; minus=np.c_[A,-B]
    return np.r_[plus,minus]

@njit(cache=True)
def energ(y,ref,P,Q,xb,xt,fi,fj,si,sj,margin,weight,power):
    n=len(P)
    Z=y.reshape(n,5)
    pod=np.zeros((n,24));td=np.zeros((n,3))
    grad=np.zeros((n,5));bd=np.zeros((n,24));ta=np.zeros((n,3))
    vst=np.empty(n);vct=np.empty(n);vcp=np.empty(n);vsp=np.empty(n);inv=np.empty(n)
    out=0.0
    for i in range(n):
        co=np.cos(Z[i,0]); ss=np.sin(Z[i,0]); cp=np.cos(Z[i,1]); sp=np.sin(Z[i,1])
        inv[i]=1./np.sqrt(Z[i,2]**2+Z[i,3]**2+Z[i,4]**2)
        vst[i],vct[i],vcp[i],vsp[i]=ss,co,cp,sp
        for k in range(24):
            pod[i,k]=co*(cp*P[i,k]+sp*Q[i,k])
        for k in range(3):
            td[i,k]=ss*Z[i,k+2]*inv[i]
        for k in (0,1):
            v=Z[i,k]-ref[i,k]
            out+=weight*v*v;grad[i,k]=2*weight*v
    for j in range(len(fi)):
        i,h=fi[j],fj[j]
        inner=0.;tail=0.
        for k in range(24):
            inner+=pod[i,k]*xb[h,k]
        for k in range(3):
            tail+=td[i,k]*xt[h,k]
        c=inner+abs(tail)-.5+margin
        if c>0.:
            sign=1. if tail>=0 else -1.
            z=(power*c)**4
            w=2*c*(1+3*z)
            out+=c*c*(1+z)
            for k in range(24):
                bd[i,k]+=w*xb[h,k]
            for k in range(3):
                ta[i,k]+=w*sign*xt[h,k]
    for j in range(len(si)):
        i,h=si[j],sj[j]
        inner=0.;tail=0.
        for k in range(24):
            inner+=pod[i,k]*pod[h,k]
        for k in range(3):
            tail+=td[i,k]*td[h,k]
        c=inner+abs(tail)-.5+margin
        if c>0.:
            sign=1. if tail>=0 else -1.
            z=(power*c)**4
            w=2*c*(1+3*z)
            out+=c*c*(1+z)
            for k in range(24):
                bd[i,k]+=w*pod[h,k]
                bd[h,k]+=w*pod[i,k]
            for k in range(3):
                ta[i,k]+=w*sign*td[h,k]
                ta[h,k]+=w*sign*td[i,k]
    for i in range(n):
        dp=0.
        for k in range(24):
            grad[i,0]-=vst[i]*(vcp[i]*P[i,k]+vsp[i]*Q[i,k])*bd[i,k]
            grad[i,1]+=vct[i]*(vcp[i]*Q[i,k]-vsp[i]*P[i,k])*bd[i,k]
        for k in range(3):
            r=Z[i,k+2]*inv[i]
            dp+=r*ta[i,k]
            grad[i,0]+=vct[i]*r*ta[i,k]
        for k in range(3):
            grad[i,k+2]=(ta[i,k]-dp*Z[i,k+2]*inv[i])*vst[i]*inv[i]
    return out,grad.ravel()

def peak(U,V,B,T):
    p,q=np.triu_indices(len(U),1)
    A=U@B.T+np.abs(V@T.T)
    S=(U@U.T+np.abs(V@V.T))[p,q]
    return A,S,p,q

def solve(job):
    chosen,seed,expand,rounds,iters,force,out=job
    rng=np.random.default_rng(seed)
    P0=CB[chosen]/np.sqrt(96.)
    Q0=CQ[chosen]
    t0=CT[chosen]
    free=[]
    first=((P0@CORE.T)*np.sqrt(1-(t0*t0).sum(1))[:,None]+np.abs(t0@TP.T)).max(0)
    hot=np.flatnonzero(first>64/128+1e-10)
    if len(hot)>130:hot=hot[np.argsort(-first[hot])[:130]]
    if force:
        free=np.flatnonzero(np.isin(C,C[hot]))
    else:
        free=hot
    ids=np.asarray(free,dtype=np.int32)
    new=np.c_[np.arcsin(np.linalg.norm(t0,axis=1)),np.zeros(len(chosen)),
              t0/np.linalg.norm(t0,axis=1,keepdims=True)]
    V0=np.r_[new,INITIAL[ids]]
    n0=len(chosen)
    P=np.r_[P0,OP[ids]];Q=np.r_[Q0,OQ[ids]]
    before=len(ids)
    best=1.
    for turn in range(rounds):
        Y=V0
        kept=np.ones(len(M),bool);kept[ids]=False
        fix=np.flatnonzero(kept)
        B=np.r_[CORE[fix],G[:,:24]]
        T=np.r_[TP[fix],G[:,24:]]
        U,W=mapped(Y,P,Q)
        A,S,sp,sq=peak(U,W,B,T)
        cut=.45 if turn>0 else .44
        i,j=np.where(A>cut)
        sb=S>.38
        lb=np.maximum(np.pi/6,Y[:,0]-.06)
        ub=np.minimum(np.pi/4,Y[:,0]+.06)
        pb=np.maximum(-np.pi/6,Y[:,1]-.06)
        pu=np.minimum(np.pi/6,Y[:,1]+.06)
        bounds=[]
        for k in range(len(Y)):
            bounds.extend([(lb[k],ub[k]),(pb[k],pu[k])])
            bounds.extend((e-.075,e+.075) for e in Y[k,2:])
        coef=(32.,42.,48.)[turn%3]
        f=minimize(energ,Y.ravel(),args=(Y.copy(),P,Q,B,T,i,j,sp[sb],sq[sb],2e-6,9e-6,coef),jac=True,
                   bounds=bounds,method='L-BFGS-B',options=dict(maxiter=iters,gtol=5e-9,ftol=1e-16,maxcor=14))
        Y=f.x.reshape(len(Y),5)
        Y[:,2:]/=np.linalg.norm(Y[:,2:],axis=1,keepdims=True)
        U,W=mapped(Y,P,Q)
        A,S,sp,sq=peak(U,W,B,T)
        v=max(A.max(),S.max(initial=0.))
        if v<best:
            best=float(v)
            np.savez_compressed(out/f'rephase_{seed}.npz',new=pack(U,W),indices=ids,
                                chosen=chosen,params=Y,peak=v)
        print(json.dumps(dict(seed=seed,turn=turn,initial=before,moved=len(ids),current=float(v),
                              best=best,peer=float(S.max(initial=0.)),
                              exterior=float(A[:,:len(fix)].max()),guards=float(A[:,len(fix):].max()))),flush=True)
        if v<.5-2e-8: break
        av=np.maximum(A[:,:len(fix)]-.5,0.)
        scores=(av**2).sum(0)
        if not np.any(scores>1e-13):
            V0=Y
            continue
        take=np.argsort(scores)[-expand:]
        pick=fix[take[scores[take]>1e-13]]
        if force and turn<4:
            pick=fix[np.isin(C[fix],C[pick])]
            if len(pick)>4*expand:pick=pick[:4*expand]
        ids=np.r_[ids,pick]
        V0=np.r_[Y,INITIAL[pick]]
        P=np.r_[P,OP[pick]];Q=np.r_[Q,OQ[pick]]
    return dict(seed=seed,source=chosen,complete=True,minimum=best)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('donors',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--edge-shell',type=Path)
    p.add_argument('--count',type=int,default=20);p.add_argument('--workers',type=int,default=10)
    p.add_argument('--expand',type=int,default=20);p.add_argument('--rounds',type=int,default=16)
    p.add_argument('--iters',type=int,default=340);p.add_argument('--seed',type=int,default=9271)
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    initialize(a)
    A=CB.astype('f8')@M.astype('f8').T/128
    t=np.abs(CT@(TP.T))
    H=CB.astype('f8')@G[:,:24].T/SQ128
    x=np.sqrt((1-(CT**2).sum(1))/(.75))
    Ro=A*x[:,None]+t
    Gp=H*x[:,None]+np.abs(CT@G[:,24:].T)
    cost=(Ro>.5+1e-12).sum(1)
    aux=(Gp>.5+1e-12).sum(1)
    largest=np.maximum(Ro.max(1),Gp.max(1))
    rng=np.random.default_rng(a.seed)
    scores=(cost+.04*aux,largest+.001*cost,aux+.06*cost+largest*.01)
    order=[np.argsort(score+rng.random(len(score))*1e-5) for score in scores]
    jobs=[]
    for i in range(a.count):
        k=order[i%3][i//3]
        jobs.append(([int(k)],int(rng.integers(1<<32)),a.expand,a.rounds,a.iters,i%3==0,a.output))
        print(json.dumps(dict(job=i,donor=int(k),seed=jobs[-1][1],degree=int(cost[k]),aux=int(aux[k]),peak=float(largest[k]))),flush=True)
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for record in pool.map(solve,jobs):
            print(json.dumps(record),flush=True)

if __name__=='__main__':main()
