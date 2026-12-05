"""Split the + and - sides of every opened midpoint into independent chord positions."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from numba import njit
from scipy.optimize import minimize
import phase_relay as pr

U3=np.sqrt(3)/2

def setup(a):
    global X,B,T,P,Q,CB,CQ,CT,ROW,G,COUNT
    pr.initialize(a)
    X=pr.X
    B=np.tile(pr.CORE,(2,1))
    T=np.r_[pr.TP,-pr.TP]
    P=np.tile(pr.OP,(2,1))
    Q=np.tile(pr.OQ,(2,1))
    G=pr.G
    CB=pr.CB/np.sqrt(96)
    CQ=pr.CQ
    CT=pr.CT
    COUNT=len(pr.M)
    key1=pr.keys(X)
    key2=pr.keys(np.rint(np.c_[B,T]*np.sqrt(128)).astype('i2'))
    _,a,b=np.intersect1d(key1,key2,return_indices=True,assume_unique=True)
    ROW=np.full(len(B),-1,dtype='i4')
    ROW[b]=a
    assert (ROW>=0).all()

@njit(cache=True)
def compose(z,P,Q):
    n=len(z)
    p=np.zeros((n,24));t=np.zeros((n,3))
    rr=np.empty(n);ss=np.empty(n)
    for i in range(n):
        a,b=z[i,0],z[i,1]
        r=np.sqrt(1-a*a*(.75+.25*b*b))
        s=1./np.sqrt(z[i,2]**2+z[i,3]**2+z[i,4]**2)
        for k in range(24):
            p[i,k]=a*(U3*P[i,k]+.5*b*Q[i,k])
        for k in range(3):
            t[i,k]=r*s*z[i,k+2]
        rr[i]=r;ss[i]=s
    return p,t,rr,ss

@njit(cache=True)
def energy(flat,ref,P,Q,xb,xt,fi,fj,pp,pq,margin,weight,power):
    n=len(P)
    Z=flat.reshape(n,5)
    b,t,rr,ss=compose(Z,P,Q)
    grad=np.zeros((n,5));bd=np.zeros((n,24));ta=np.zeros((n,3))
    loss=0.
    for i in range(n):
        for k in (0,1):
            delta=Z[i,k]-ref[i,k]
            grad[i,k]=2*weight*delta
            loss+=weight*delta*delta
    for z in range(len(fi)):
        i,j=fi[z],fj[z]
        c=-.5+margin
        for k in range(24):
            c+=b[i,k]*xb[j,k]
        for k in range(3):
            c+=t[i,k]*xt[j,k]
        if c>0.:
            zz=(power*c)**4
            w=2*c*(1+3*zz)
            loss+=c*c*(1+zz)
            for k in range(24):
                bd[i,k]+=w*xb[j,k]
            for k in range(3):
                ta[i,k]+=w*xt[j,k]
    for z in range(len(pp)):
        i,j=pp[z],pq[z]
        c=-.5+margin
        for k in range(24):
            c+=b[i,k]*b[j,k]
        for k in range(3):
            c+=t[i,k]*t[j,k]
        if c>0.:
            zz=(power*c)**4
            w=2*c*(1+3*zz)
            loss+=c*c*(1+zz)
            for k in range(24):
                bd[i,k]+=w*b[j,k];bd[j,k]+=w*b[i,k]
            for k in range(3):
                ta[i,k]+=w*t[j,k];ta[j,k]+=w*t[i,k]
    for i in range(n):
        a,h=Z[i,0],Z[i,1]
        dot=0.
        for k in range(3):
            dot+=ta[i,k]*Z[i,2+k]*ss[i]
        grad[i,0]-=dot*a*(.75+.25*h*h)/rr[i]
        grad[i,1]-=dot*.25*a*a*h/rr[i]
        for k in range(24):
            grad[i,0]+=(U3*P[i,k]+.5*h*Q[i,k])*bd[i,k]
            grad[i,1]+=.5*a*Q[i,k]*bd[i,k]
        for k in range(3):
            grad[i,k+2]=(ta[i,k]-dot*Z[i,k+2]*ss[i])*ss[i]*rr[i]
    return loss,grad.ravel()

def metrics(U,V,B,T):
    p,q=np.triu_indices(len(U),1)
    A=U@B.T+V@T.T
    S=(U@U.T+V@V.T)[p,q]
    return A,S,p,q

def start(chosen):
    pp=CB[chosen]
    qq=CQ[chosen]
    tt=CT[chosen]
    radius=np.sqrt((1-(tt*tt).sum(1))/.75)
    return pp,qq,np.c_[radius,np.zeros(len(chosen)),tt/np.linalg.norm(tt,axis=1,keepdims=True)]

def solve(job):
    chosen,sign,seed,exp,rounds,iters,out=job
    rng=np.random.default_rng(seed)
    P0,Q0,S0=start(chosen)
    S0[:,2:]*=sign
    n0=len(chosen)
    U,V,_,_=compose(S0,P0,Q0)
    pre,maxi,_,_=metrics(U,V,B,T)
    degree=np.count_nonzero(pre>.5000001)
    h=np.flatnonzero((pre>.5000001).any(0))
    if len(h)>180:
        h=h[np.argsort(-pre[:,h].max(0))[:180]]
    if seed%3==0:
        body=h%COUNT
        local=np.flatnonzero(np.isin(pr.C,pr.C[body]))
        ids=np.unique(np.r_[h,local,local+COUNT]).astype('i4')
    else:
        ids=h.astype('i4')
    if len(ids)>220:
        ids=ids[np.argsort(-pre[:,ids].max(0))[:220]]
    I=np.c_[np.ones(len(B)),np.zeros(len(B)),2*T]
    Pm=np.r_[P0,P[ids]];Qm=np.r_[Q0,Q[ids]]
    A=np.r_[S0,I[ids]]
    if seed%4==0:
        A[1:,1]=rng.normal(0,.026,len(A)-1)
    best=1.
    for turn in range(rounds):
        stay=np.ones(len(B),bool);stay[ids]=False
        kk=np.flatnonzero(stay)
        xb=np.r_[B[stay],G[:,:24]]
        xt=np.r_[T[stay],G[:,24:]]
        U,W,_,_=compose(A,Pm,Qm)
        if turn==0:
            cutoff=.419
        else:
            cutoff=.445
        v,peer,p,q=metrics(U,W,xb,xt)
        u,t=np.where(v>cutoff)
        keep=peer>.377
        bounds=[]
        for i in range(len(A)):
            bounds.extend([(max(.57,A[i,0]-.050),min(1.,A[i,0]+.050)),
                           (max(-.92,A[i,1]-.11),min(.92,A[i,1]+.11))])
            bounds.extend((a-.08,a+.08) for a in A[i,2:])
        op=minimize(energy,A.ravel(),args=(A.copy(),Pm,Qm,xb,xt,u,t,p[keep],q[keep],1.2e-6,
                         1.8e-6,(32.,55.,43.)[turn%3]),jac=True,bounds=bounds,method='L-BFGS-B',
                         options=dict(maxiter=iters,ftol=1e-16,gtol=4e-9,maxcor=14))
        A=op.x.reshape(len(A),5);A[:,2:]/=np.linalg.norm(A[:,2:],axis=1,keepdims=True)
        U,W,_,_=compose(A,Pm,Qm)
        v,peer,p,q=metrics(U,W,xb,xt)
        top=max(v.max(),peer.max(initial=-1.))
        if top<best:
            best=float(top)
            np.savez_compressed(out/f'signed_{seed}.npz',new=np.c_[U,W],drop=ROW[ids],candidate=chosen,
                                moved=ids,maximum=best)
        print(json.dumps(dict(seed=seed,turn=turn,free=len(ids),initial_toll=int(degree),
                             peer=float(peer.max(initial=-1.)),maximum=float(top),
                             guards=float(v[:,len(kk):].max()))),flush=True)
        if best<.5-2e-8: break
        hot=(np.maximum(v[:,:len(kk)]-.5,0.)**2).sum(0)
        t=np.argsort(hot)[-exp:]
        i=kk[t[hot[t]>2e-14]]
        ids=np.r_[ids,i]
        Pm=np.r_[Pm,P[i]];Qm=np.r_[Qm,Q[i]]
        A=np.r_[A,I[i]]
    return dict(seed=seed,source=chosen,complete=True,minimum=best)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('donors',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--edge-shell',type=Path)
    p.add_argument('--count',type=int,default=20);p.add_argument('--workers',type=int,default=10)
    p.add_argument('--expand',type=int,default=22);p.add_argument('--rounds',type=int,default=14)
    p.add_argument('--iters',type=int,default=340);p.add_argument('--seed',type=int,default=19271)
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    setup(a)
    idx=np.arange(len(CB)); U,V,_,_=compose(start(idx)[2],CB,CQ)
    F=U@B.T;T0=V@T.T
    H=U@G[:,:24].T
    TT=V@G[:,24:].T
    scores=[]
    for j in [-1,1]:
        C=F+j*T0;D=H+j*TT
        costs=np.count_nonzero(C>.5000001,axis=1)
        debts=np.count_nonzero(D>.5000001,axis=1)
        maxdot=np.maximum(C.max(1),D.max(1))
        for i in range(len(idx)):scores.append((int(i),j,int(costs[i]),int(debts[i]),float(maxdot[i])))
    rng=np.random.default_rng(a.seed)
    order=[sorted(scores,key=lambda a:a[2]+a[3]*4+.1*a[4]),sorted(scores,key=lambda a:a[4]+.001*a[2]+.003*a[3])]
    jobs=[]
    for i in range(a.count):
        q,s,n,d,m=order[i%2][i//2]
        jobs.append(([int(q)],s,int(rng.integers(1<<32)),a.expand,a.rounds,a.iters,a.output))
        print(json.dumps(dict(job=i,seed=jobs[-1][2],candidate=q,sign=s,toll=n,aux=d,maximum=m)),flush=True)
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for record in pool.map(solve,jobs):
            print(json.dumps(record),flush=True)

if __name__=='__main__':main()
