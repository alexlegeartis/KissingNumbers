"""Build a pointwise native-fibre and literal peripheral replacement bank."""
import argparse
import json
from itertools import product
from pathlib import Path
import sys
import numpy as np
from menus import key,pos

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dim27_discrete_20261121'))
from source import checked_archive


def filter_pts(A,B,X,fast=False):
    T=np.ascontiguousarray(X.astype('f').T);keep=[]
    for i in range(0,len(A),384):
        u=A[i:i+384].astype('f')@T
        if fast or not B[i:i+len(u)].any():g=(u<=64).all(1)
        else:g=~pos(u.astype('i2')-64,(B[i:i+len(u)].astype('f')@T).astype('i2')).any(1)
        keep.append(g)
    return np.concatenate(keep) if keep else np.empty(0,bool)


def refill_filter(M,T,F):
    # Compress the fixed midpoint stock by its tail. A pure-I or pure-J
    # contact body remembers only one small body-support function per tail.
    ts,group=np.unique(F[:,24:],axis=0,return_inverse=True);axes=np.flatnonzero(M.any(0))
    bank=[np.unique(F[group==k][:,axes],axis=0).astype('f').T for k in range(len(ts))]
    allow=64-T@ts.T;solutions=[]
    for i in range(0,len(M),256):
        z=M[i:i+256][:,axes].astype('f')
        H=np.stack([(z@f).max(1) for f in bank],axis=1)
        u,v=np.where((H[:,None,:]<=allow).all(2))
        solutions.append(np.c_[M[i+u],T[v]])
    return np.concatenate(solutions) if solutions else np.empty((0,27),'i2')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('menu',type=Path)
    p.add_argument('output',type=Path);p.add_argument('--classes',type=int,nargs='+',default=[47]);p.add_argument('--refill',action='store_true')
    p.add_argument('--refill-cost',type=int,default=128)
    a=p.parse_args();z=np.load(a.stock);m=np.load(a.menu);X,L,site,J,K,W=[z[k] for k in ('base','shell','old_site','J','K','projection')]
    i=np.isin(site//32,a.classes);guard=(site<0)&np.any(X[:,24:]!=0,axis=1);active=i|guard
    F=X[~active];FO=X[active];fixed=np.flatnonzero(~active)
    with checked_archive('d27_certificate.npz') as H:
        O=H['added_integer'][H['midpoint_rows']];e=H['midpoint_endpoints'];drop=H['deleted_leech_indices']
        S0=np.argsort(key(X));K0=key(X)[S0];found=np.searchsorted(K0,key(O));assert np.array_equal(K0[found],key(O));row=S0[found]
    can=np.setdiff1d(drop,e[~active[row]].ravel());obs=np.pad(L[can],((0,0),(0,3))).astype('i2')
    obs=obs[filter_pts(obs,np.zeros_like(obs),F,fast=True)]
    A=[FO,obs];B=[np.zeros_like(FO),np.zeros_like(obs)];typ=[np.full(len(FO),0),np.full(len(obs),1)]
    GB=np.any(F[:,24:]!=0,axis=1)
    # The native point menus include every midpoint and single-axis split
    # used by the full-state trial. Filter without requiring whole states.
    for c in a.classes:
        AA,BB=m['a'][c],m['b'][c];Fh,gi=np.unique(F[:,K],axis=0,return_inverse=True)
        tmax=(W[c*32:(c+1)*32].astype('f')@F[:,J].astype('f').T).astype('i2')
        cc=np.full((32,len(Fh)),-128,'i2');
        for k,r in enumerate(tmax):np.maximum.at(cc[k],gi,r)
        fr=Fh.astype('i2');p0=AA@fr.T;p1=BB@fr.T
        for k in range(32):
            ok=~pos(p0+(cc[k]-64),p1).any(1)
            A0=np.zeros((ok.sum(),27),'i2');B0=A0.copy();A0[:,J]=W[c*32+k];A0[:,K]=AA[ok];B0[:,K]=BB[ok]
            A.append(A0);B.append(B0);typ.append(np.full(len(A0),2))
    if a.refill:
        H0=[]
        P=np.zeros((len(W),27),'i2');P[:,J]=W;H0.append(P)
        U=z['frames'][:,:8,:8].reshape(-1,8);G=np.zeros((2*len(U),27),'i2');G[:,K[:8]]=np.r_[U,-U];H0.append(G)
        E=8*np.eye(3,dtype='i2');T=np.r_[E,-E]
        v=np.concatenate([refill_filter(h[:,:24],T,F[GB]) for h in H0]);v=v[filter_pts(v,np.zeros_like(v),F[~GB],True)]
        # This direct shell check protects the construction even if the frame
        # sources change. The contact-centroid loop below needs no such scan.
        A.append(v);B.append(np.zeros_like(v));typ.append(np.full(len(v),3))
        roots=L[can];sq=(roots[:,J].astype('i4')**2).sum(1)
        T=np.asarray([u for u in product((-4,0,4),repeat=3) if np.count_nonzero(u)==2],dtype='i2')
        for strip in (0,128):
            v=roots[sq==strip];i,j=np.where(np.triu(v@v.T==64,1));M=(v[i]+v[j])//2
            Xb=refill_filter(M,T,F[GB])
            T0=np.ascontiguousarray(FO.astype('f').T);keep=[]
            for h in range(0,len(Xb),384):keep.append((Xb[h:h+384].astype('f')@T0>64).sum(1)<=a.refill_cost)
            if keep:Xb=Xb[np.concatenate(keep)]
            A.append(Xb);B.append(np.zeros_like(Xb));typ.append(np.full(len(Xb),4))
    n0=len(FO);AA=np.concatenate(A);BB=np.concatenate(B);TT=np.concatenate(typ)
    C,at,iv=np.unique(np.c_[AA,BB],axis=0,return_index=True,return_inverse=True)
    AA,BB=C[:,:27],C[:,27:];TT=TT[at]
    assert np.all((AA.astype('i8')**2+2*BB.astype('i8')**2).sum(1)==128) and np.all((AA*BB).sum(1)==0)
    old=np.unique(iv[:n0]);assert len(old)==n0
    M=[];N=[];X0=AA.astype('f');X1=BB.astype('f')
    for i in range(0,len(AA),320):
        j=i+len(AA[i:i+320]);u=(X0[i:j]@X0.T+2*(X1[i:j]@X1.T)).astype('i2')-64
        v=(X0[i:j]@X1.T+X1[i:j]@X0.T).astype('i2')
        a0,b0=np.where(pos(u,v));use=a0+i<b0;M.append(a0[use]+i);N.append(b0[use])
    u,v=np.concatenate(M),np.concatenate(N)
    print(json.dumps(dict(classes=a.classes,mandatory=len(fixed),old_vars=n0,total_vars=len(AA),
                          kinds=np.bincount(TT).tolist(),conflicts=len(u))),flush=True)
    np.savez_compressed(a.output,a=AA,b=BB,kind=TT,old=old,fixed=fixed,i=u,j=v,J=J)


if __name__=='__main__':main()
