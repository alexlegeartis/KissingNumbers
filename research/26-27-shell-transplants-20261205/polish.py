"""Snap near-original rows back exactly, then solve a tangent margin LP."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from ambient import ROOT2, scan, unit


def peak(X,Y):
    r,s=np.triu_indices(len(X),1)
    uv=(X@X.T)[r,s]
    p,q,d=scan(X,Y,.4998)
    return max(uv.max(initial=-1.),d.max(initial=-1.)), uv, p,q,d


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path)
    ap.add_argument('iterate',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--snap',type=float,default=.001)
    ap.add_argument('--radius',type=float,default=.00012)
    ap.add_argument('--rounds',type=int,default=10)
    ap.add_argument('--variant',action='store_true')
    a=ap.parse_args()
    stock=np.load(a.input); z=np.load(a.iterate)
    integers=stock['retiled' if a.variant else 'integer']
    old=np.r_[integers,stock['frac']/stock['den'][:,None]]/ROOT2
    xi=z['ids']; X=z['new']/ROOT2
    prefix=len(X)-len(xi)
    shift=np.linalg.norm(X[prefix:]-old[xi],axis=1)
    fix=shift<a.snap/ROOT2
    keep=z['keep'].copy(); keep[xi[fix]]=True
    ids=xi[~fix]
    X=np.r_[X[:prefix],X[prefix:][~fix]]
    Y=old[keep]
    d=X.shape[1]; n=len(X)
    r,s=np.triu_indices(n,1)
    best=1.
    for turn in range(a.rounds):
        v,h,i,j,e=peak(X,Y)
        if v<best:
            best=v
            np.savez_compressed(a.output,new=X*ROOT2,keep=keep,ids=ids,drop=z['drop'],maximum=v)
        radius=a.radius*(.85**(turn//2))
        cutoff=.5-min(.004,12*radius)
        u,w,hf=scan(X,Y,cutoff)
        sel=h>cutoff
        rr,ss,hm=r[sel],s[sel],h[sel]
        gf=Y[w]-hf[:,None]*X[u]
        gr=X[ss]-hm[:,None]*X[rr]
        gs=X[rr]-hm[:,None]*X[ss]
        ne=len(u)+len(rr)
        k=np.arange(d)
        Rf=np.arange(len(u))
        Rp=np.arange(len(u),ne)
        rows=np.r_[np.repeat(Rf,d),np.repeat(Rp,d),np.repeat(Rp,d),np.arange(ne)]
        cols=np.r_[(u[:,None]*d+k).ravel(),(rr[:,None]*d+k).ravel(),(ss[:,None]*d+k).ravel(),np.full(ne,n*d)]
        vals=np.r_[gf.ravel(),gr.ravel(),gs.ravel(),np.ones(ne)]
        M=coo_matrix((vals,(rows,cols)),shape=(ne,n*d+1)).tocsr()
        cost=np.r_[np.zeros(n*d),-1.]
        b=.5-np.r_[hf,hm]
        res=linprog(cost,A_ub=M,b_ub=b,bounds=[(-radius,radius)]*(n*d)+[(None,None)],
                    method='highs',options={'threads':1,'primal_feasibility_tolerance':1e-9,
                                            'dual_feasibility_tolerance':1e-9})
        print(json.dumps(dict(turn=turn,movable=n,maxdot=v,tangent_margin=float(-res.fun) if res.success else None,
                              constraints=ne,exterior=len(u),roundoff=.5-v)),flush=True)
        if v<.5-2e-10 or not res.success:break
        Y0=unit(X+res.x[:-1].reshape(n,d))
        # Keep the verified numeric maximum monotone, not the linearized prediction.
        v0,*_=peak(Y0,Y)
        if v0<v:
            X=Y0
        else:
            found=False
            for scale in [.45,.18,.07,.02]:
                X0=unit(X+scale*res.x[:-1].reshape(n,d))
                q,*_=peak(X0,Y)
                if q<v:
                    X=X0;found=True;break
            if not found:break

if __name__=='__main__':
    main()
