"""Release individual rays after a joint light-frame fit."""
import argparse
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize
from refill import scan
from fit_grid import unit
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'26-27-shell-transplants-20261205'))
from ambient import active


def excise(X,F,k):
    fixed=np.ones(len(F),dtype=bool)
    moving=np.ones(len(X),dtype=bool)
    for turns in range(k):
        A=X[moving]
        B=F[fixed]
        afi=np.flatnonzero(moving)
        bfi=np.flatnonzero(fixed)
        FF=np.ascontiguousarray(B.T,dtype='f')
        v=np.zeros(len(A));w=np.zeros(len(B))
        for i in range(0,len(A),20):
            h=np.maximum(A[i:i+20].astype('f')@FF-.500015,0.)
            h*=h
            v[i:i+len(h)]+=h.sum(1)
            w+=h.sum(0)
        M=np.maximum(A@A.T-.500015,0.)
        np.fill_diagonal(M,0.)
        v+=(M*M).sum(1)
        a=int(np.argmax(v));b=int(np.argmax(w))
        if v[a]<=0 and w[b]<=0:
            break
        if v[a]>=w[b]:
            moving[afi[a]]=False
        else:
            fixed[bfi[b]]=False
    return moving,fixed


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fit',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--rounds',type=int,default=20)
    parser.add_argument('--iters',type=int,default=150)
    parser.add_argument('--trust',type=float,default=.021)
    parser.add_argument('--top',type=int,default=16)
    parser.add_argument('--margin',type=float,default=.000025)
    parser.add_argument('--exp',type=float,default=-270.)
    parser.add_argument('--cut',type=int,default=0)
    args=parser.parse_args()
    Z=dict(np.load(args.fit))
    F=Z['fixed'].astype('f8')/np.sqrt(128)
    X=unit(Z['xyz'])
    if args.cut:
        move,keep=excise(X,F,args.cut)
        print('paid fixed rows',int((~keep).sum()),'paid moving rows',int((~move).sum()),flush=True)
        Z.update(fixed=Z['fixed'][keep],raw=Z['raw'][move],cut_fixed=np.flatnonzero(~keep),
                 cut_moving=np.flatnonzero(~move))
        X,F=X[move],F[keep]
    F0=np.ascontiguousarray(F.T,dtype='f')
    P=X.copy()
    state=[set() for _ in X]
    peer=set()
    best=1.
    stable=P.copy()
    t=args.trust
    for i in range(args.rounds+1):
        peak,a,b=scan(P,F0,state,args.top)
        peer.update(zip(a.tolist(),b.tolist()))
        e,f=np.array(sorted(peer),dtype='i4').T
        print(i,'max',round(peak,9),'guard cuts',sum(map(len,state)),'peer cuts',len(e),'trust',t,flush=True)
        if peak<best:
            best=peak
            stable=P.copy()
            ans=Z.copy();ans.update(xyz=P,peak=peak,full_ambient=True)
            np.savez_compressed(args.output,**ans)
        elif peak>best+.014:
            P=stable
            t*=.63
        if peak<.5-2e-6 or i==args.rounds:
            break
        a=np.repeat(np.arange(len(X),dtype='i4'),[len(h) for h in state])
        b=np.concatenate([np.array(sorted(q),dtype='i4') for q in state])
        bounds=list(zip((P-t).ravel(),(P+t).ravel()))
        opt=minimize(active,P.ravel(),args=(X,a,b,len(a),e,f,F,args.margin,.00008,args.exp),
                     jac=True,method='L-BFGS-B',bounds=bounds,
                     options=dict(maxiter=args.iters,ftol=1e-14,gtol=4e-9))
        P=unit(opt.x.reshape(-1,27))


if __name__=='__main__':
    main()
