"""Refit light projections and all residual rows under a shared-centre constraint."""
import argparse
from pathlib import Path
import numpy as np
from numba import njit
from scipy.optimize import minimize
from fit_grid import setup,unit,top_indices


@njit(cache=True)
def components(v,n):
    Z=v[:17*n].reshape(n,17)
    W=v[17*n:].reshape(-1,11)
    U=Z.copy()
    V=W.copy()
    zn=np.empty(n)
    wn=np.empty(len(W))
    for i in range(n):
        d=0.
        for j in range(17):
            d+=Z[i,j]*Z[i,j]
        zn[i]=1./np.sqrt(d)
        for j in range(17):
            U[i,j]=Z[i,j]*zn[i]
    for i in range(len(W)):
        d=0.
        for j in range(11):
            d+=W[i,j]*W[i,j]
        wn[i]=1./np.sqrt(d)
        for j in range(11):
            V[i,j]=W[i,j]*wn[i]
    return U,V,zn,wn


@njit(cache=True)
def loss(v,n,s,F,G,fi,fj,pi,pj,reference,init,margin,penalty,aggregate):
    U,V,un,vn=components(v,n)
    g=np.zeros_like(U)
    h=np.zeros_like(V)
    f=0.
    for i in range(n):
        for j in range(17):
            a=U[i,j]-reference[i,j]
            g[i,j]=2*penalty*a
            f+=penalty*a*a
    for i in range(len(V)):
        for j in range(11):
            a=V[i,j]-init[i,j]
            h[i,j]=.6*penalty*a
            f+=.3*penalty*a*a
    for e in range(len(fi)):
        i,j=fi[e],fj[e]
        p=s[i]
        a=0.;b=0.
        for k in range(16):
            a+=U[p,k]*F[j,k]
        for k in range(11):
            b+=V[i,k]*G[j,k]
        d=a+U[p,16]*b-.5+margin
        if d>0:
            t=aggregate*d*d
            f+=d*d*(1.+t)
            c=2*d*(1.+2.*t)
            for k in range(16):
                g[p,k]+=c*F[j,k]
            g[p,16]+=c*b
            for k in range(11):
                h[i,k]+=c*U[p,16]*G[j,k]
    for e in range(len(pi)):
        i,j=pi[e],pj[e]
        p,q=s[i],s[j]
        a=0.;b=0.
        for k in range(16):
            a+=U[p,k]*U[q,k]
        for k in range(11):
            b+=V[i,k]*V[j,k]
        d=a+U[p,16]*U[q,16]*b-.5+margin
        if d>0:
            t=aggregate*d*d
            f+=d*d*(1.+t)
            c=2*d*(1.+2.*t)
            for k in range(16):
                g[p,k]+=c*U[q,k]
                g[q,k]+=c*U[p,k]
            g[p,16]+=c*U[q,16]*b
            g[q,16]+=c*U[p,16]*b
            for k in range(11):
                h[i,k]+=c*U[p,16]*U[q,16]*V[j,k]
                h[j,k]+=c*U[p,16]*U[q,16]*V[i,k]
    for i in range(n):
        d=0.
        for k in range(17):
            d+=U[i,k]*g[i,k]
        for k in range(17):
            g[i,k]=(g[i,k]-d*U[i,k])*un[i]
    for i in range(len(V)):
        d=0.
        for k in range(11):
            d+=V[i,k]*h[i,k]
        for k in range(11):
            h[i,k]=(h[i,k]-d*V[i,k])*vn[i]
    return f,np.concatenate((g.ravel(),h.ravel()))


def coordinates(Z,U,V,s):
    R=np.zeros((len(V),27))
    R[:,Z['I']]=U[s,:16]
    R[:,Z['J']]=U[s,16,None]*V
    return R


def scan(R,F,cut,mode):
    f=-2.
    for a in range(0,len(R),16):
        b=min(len(R),a+16)
        G=R[a:b].astype('f')@F
        p,w=top_indices(G,np.zeros((b-a,1)),np.zeros(F.shape[1],dtype='i4'),
                        np.ones(b-a),.467,mode)
        f=max(f,w)
        for k,q in enumerate(p):
            cut[a+k].update(int(x) for x in q if x>=0)
    L=R.astype('f')
    dot=L@L.T
    i,j=np.where(np.triu(dot>.458,1))
    peak=max(f,np.max(dot[i,j],initial=0))
    return float(peak),i.astype('i4'),j.astype('i4')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('packets',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--ids',type=int,nargs='+',default=(0,7))
    parser.add_argument('--patch',type=int,default=32)
    parser.add_argument('--iterations',type=int,default=150)
    parser.add_argument('--rounds',type=int,default=14)
    parser.add_argument('--seed',type=int,default=903)
    parser.add_argument('--penalty',type=float,default=.004)
    parser.add_argument('--resume',type=Path)
    parser.add_argument('--trust',type=float,default=.029)
    parser.add_argument('--margin',type=float,default=3e-5)
    parser.add_argument('--top',type=int,default=14)
    parser.add_argument('--boundary',action='store_true')
    parser.add_argument('--aggregate',type=float,default=450.)
    args=parser.parse_args()
    Z=setup(args.stock,args.packets,args.ids,args.patch,args.seed,args.boundary)
    n=len(Z['counts'])
    s=np.repeat(np.arange(n,dtype='i4'),Z['counts'])
    F=Z['fixed'].astype('f8')/np.sqrt(128)
    F0=np.ascontiguousarray(F.T,dtype='f')
    FL=np.ascontiguousarray(F[:,Z['I']])
    FH=np.ascontiguousarray(F[:,Z['J']])
    Q=unit(np.c_[Z['centre']/8,np.ones(n)])
    R=Z['res']/8.
    A,B=Q.copy(),R.copy()
    if args.resume:
        with np.load(args.resume) as old:
            assert np.array_equal(old['site'],Z['site']) and np.array_equal(old['packet'],Z['packet'])
            A=old['projections']
            if 'residual' in old.files:
                B=old['residual']
    else:
        rng=np.random.default_rng(args.seed)
        A=unit(A+rng.normal(0,.01,A.shape))
        B=unit(B+rng.normal(0,.01,B.shape))
    ref=np.r_[Q.ravel(),R.ravel()]
    print('nominal count',len(Z['fixed'])+len(R),'movable sites by grid',
          np.unique(Z['packet'],return_counts=True),flush=True)
    start=np.r_[A.ravel(),B.ravel()]
    cur=start.copy()
    best=1.
    trust=args.trust
    active=[set() for _ in s]
    pairs=set()
    for k in range(args.rounds+1):
        U,V,*_=components(start,n)
        P=coordinates(Z,U,V,s)
        peak,i,j=scan(P,F0,active,args.top)
        pairs.update(zip(i.tolist(),j.tolist()))
        # Keep previous active peer contacts in the optimization.
        ix,jx=np.array(sorted(pairs),dtype='i4').T
        print(k,'peak',round(peak,9),'guard cuts',sum(map(len,active)),'peer cuts',len(ix),
              'trust',round(trust,5),flush=True)
        cand=np.r_[U.ravel(),V.ravel()]
        if peak<best:
            best=peak
            cur=cand
            np.savez_compressed(args.output,**Z,xyz=P,projections=U,residual=V,peak=best)
        elif peak>best+.014:
            cand=cur
            trust*=.65
        if best<.5-2e-6 or k==args.rounds:
            break
        a=np.repeat(np.arange(len(s),dtype='i4'),[len(p) for p in active])
        b=np.concatenate([np.array(sorted(q),dtype='i4') for q in active])
        lim=np.maximum(ref-.55,cand-trust)
        lim[16:17*n:17]=np.maximum(lim[16:17*n:17],.48)
        sup=np.maximum(lim,np.minimum(ref+.55,cand+trust))
        opt=minimize(loss,np.minimum(sup,np.maximum(lim,cand)),
                     args=(n,s,FL,FH,a,b,ix,jx,Q,R,args.margin,args.penalty,args.aggregate),
                     jac=True,method='L-BFGS-B',bounds=list(zip(lim,sup)),
                     options=dict(maxiter=args.iterations,ftol=1e-14,gtol=4e-9))
        start=opt.x


if __name__=='__main__':
    main()
