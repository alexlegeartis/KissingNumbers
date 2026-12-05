"""Monotone, full-exterior polishing of the widest boundary-wave openings."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'26-27-shell-transplants-20261205'))
from ambient import scan,unit


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('fit',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--rounds',type=int,default=30);p.add_argument('--radius',type=float,default=.008);p.add_argument('--breadth',type=int,default=16)
    p.add_argument('--cuts',type=int,default=0)
    p.add_argument('--alt',action='store_true');a=p.parse_args()
    Z=np.load(a.fit);F=np.load(a.stock)['coordinates' if a.alt else 'base'].astype('f8')/np.sqrt(128)
    V=Z['xyz'];fixed=Z['keep'];released=Z['release'];best=2.;still=0
    for k in range(a.rounds):
        Y=F[fixed];n,d=V.shape;p0,q0=np.triu_indices(n,1)
        peak=lambda x:max((x@x.T)[p0,q0].max(),scan(x,Y,.49)[2].max(initial=-1.))
        v0=peak(V)
        if v0<best:
            best=v0;np.savez_compressed(a.output,xyz=V,keep=fixed,release=released,worst=v0,source=Z['source'],scope='pinned')
        if v0<.5-2e-8:break
        rad=a.radius*(.85**(still//2));cut=max(.47,v0-(.019 if still<2 else .033))
        u,v,g=scan(V,Y,cut);h=(V@V.T)[p0,q0];take=h>cut;j,l=p0[take],q0[take];h=h[take]
        if a.cuts:
            ix=np.lexsort((-g,u));cnt=np.bincount(u,minlength=n);start=np.repeat(np.cumsum(cnt)-cnt,cnt)
            sub=ix[np.arange(len(ix))-start<a.cuts]
            u,v,g=u[sub],v[sub],g[sub]
        e=len(u);f=len(j);b=e+f
        e0=np.arange(e);f0=np.arange(e,b);e1=np.arange(d)
        gf=Y[v]-g[:,None]*V[u];g0=V[l]-h[:,None]*V[j];g1=V[j]-h[:,None]*V[l]
        M=coo_matrix((np.r_[gf.ravel(),g0.ravel(),g1.ravel(),np.ones(b)],
            (np.r_[np.repeat(e0,d),np.repeat(f0,d),np.repeat(f0,d),np.arange(b)],
             np.r_[(u[:,None]*d+e1).ravel(),(j[:,None]*d+e1).ravel(),(l[:,None]*d+e1).ravel(),np.full(b,n*d)])),shape=(b,n*d+1)).tocsr()
        x=linprog(np.r_[np.zeros(n*d),-1.],A_ub=M,b_ub=v0-np.r_[g,h],bounds=[(-rad,rad)]*(n*d)+[(0,None)],method='highs-ds',
                  options={'threads':1,'time_limit':10.,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
        print(json.dumps(dict(round=k,vars=n,peak=v0,ext=e,peer=f,tangent=float(x.x[-1]) if x.success else None)),flush=True)
        if x.success:
            delta=x.x[:-1].reshape(n,d)
            before=V
            for s in [1.,.55,.25,.10]:
                W=unit(before+s*delta)
                if peak(W)<v0-2e-8:V=W;break
            if V is not before:
                still=0;continue
        still+=1
        if still>=2:
            if not len(v):break
            ids,inv=np.unique(v,return_inverse=True);cost=np.bincount(inv,weights=np.maximum(g-.5,0)**2)
            j=ids[np.argsort(cost)[-a.breadth:]];leave=fixed[j];released=np.r_[released,leave]
            V=np.r_[V,F[leave]];fixed=np.delete(fixed,j);still=0

if __name__=='__main__':main()
