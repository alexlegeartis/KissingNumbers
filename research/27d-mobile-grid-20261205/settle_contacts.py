"""Small spherical contact projections with repeated full separation scans."""
import argparse
from pathlib import Path
import numpy as np
from numba import njit
from polish import pairs


@njit(cache=True)
def nrm(x):
    t=0.
    for i in range(len(x)):
        t+=x[i]*x[i]
    return np.sqrt(t)


@njit(cache=True)
def projections(P,F,a,b,e,f,steps,limit,seed):
    np.random.seed(seed)
    P=P.copy()
    order=np.arange(len(a)+len(e))
    for rep in range(steps):
        if rep%6==0:
            np.random.shuffle(order)
        for k in order:
            movable=k<len(a)
            if movable:
                i,j=a[k],b[k]
                Y=P[j].copy()
            else:
                i,j=e[k-len(a)],f[k-len(a)]
                Y=F[j]
            X=P[i].copy()
            d=0.
            for c in range(len(X)):
                d+=X[c]*Y[c]
            if d<=limit:
                continue
            b0=(d-limit)/((2 if movable else 1)*(1-d*d))
            for c in range(len(X)):
                P[i,c]=X[c]-b0*(Y[c]-d*X[c])
            P[i]/=nrm(P[i])
            if movable:
                for c in range(len(X)):
                    P[j,c]=Y[c]-b0*(X[c]-d*Y[c])
                P[j]/=nrm(P[j])
    return P


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fit',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--rounds',type=int,default=32)
    parser.add_argument('--target',type=float,default=.499997)
    parser.add_argument('--scan',type=int,default=18)
    args=parser.parse_args()
    Z=dict(np.load(args.fit))
    F=Z['fixed'].astype('f8')/np.sqrt(128)
    Ft=np.ascontiguousarray(F.T,dtype='f')
    X=Z['xyz']
    peak=1.
    left=set();right=set()
    for i in range(args.rounds):
        v,a,b,_,e,f=pairs(X,F,Ft,.49990,args.scan)
        left.update(zip(a.tolist(),b.tolist()))
        right.update(zip(e.tolist(),f.tolist()))
        if v<peak:
            peak=v
            out=Z.copy();out.update(xyz=X,peak=v)
            np.savez_compressed(args.output,**out)
        print(i,round(v,11),len(left),len(right),flush=True)
        if v<.5-2e-6:
            break
        a,b=np.array(sorted(left),dtype='i4').T
        e,f=np.array(sorted(right),dtype='i4').T
        X=projections(X,F,a,b,e,f,70,args.target,49202+i)


if __name__=='__main__':
    main()
