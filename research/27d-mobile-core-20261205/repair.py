"""Sparse tangent minimax on only the representatives of a crowded interface."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from settle import floor


def unit(X):return X/np.linalg.norm(X,axis=1,keepdims=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('fit',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--radius',type=float,default=.00010);p.add_argument('--rounds',type=int,default=10);p.add_argument('--enlarge',type=int,default=0)
    p.add_argument('--cuts',type=int,default=0)
    p.add_argument('--seconds',type=int,default=22);p.add_argument('--method',default='highs-ipm');a=p.parse_args()
    Z=dict(np.load(a.fit));D=dict(np.load(a.stock));G=Z['orbit'];Q=Z['xyz'][:len(Z['xyz'])//len(G)].astype('f8');Q=unit(Q);f0=unit(floor(D,Z).astype('f8'))
    n=len(Q);gram=(Q[None,:,:]*G[:,None,:])@Q.T;np.fill_diagonal(gram[0],-2)
    harsh=gram.max(0);move=np.flatnonzero((harsh>.49999970).any(0))
    if a.enlarge:
        m2=harsh[move];adj=np.max(m2,axis=0);m0=np.zeros(n,bool);m0[move]=True;keys=np.flatnonzero(~m0)
        q=keys[np.argsort(adj[keys])[-a.enlarge:]];move=np.union1d(move,q)
    if not len(move):return
    fix=np.ones(n,bool);fix[move]=False;P=Q[move];F=np.r_[f0,(Q[fix][None,:,:]*G[:,None,:]).reshape(-1,27)];FT=np.ascontiguousarray(F.T);nf=len(F)
    n=len(P);a0,b0=np.triu_indices(n);good=np.ones((len(G),len(a0)),bool);good[0]=a0!=b0;d=np.arange(27);best=2.;extra=set()
    def scan(X):
        H=((X[None,:,:]*G[:,None,:])@X.T)[:,a0,b0];q=X@FT
        return max(float(H[good].max(initial=-1.)),float(q.max(initial=-1.))),H,q
    for k in range(a.rounds):
        v,H,q=scan(P)
        if v<best:
            best=v;Q[move]=P;ans=Z.copy();ans.update(xyz=(Q[None,:,:]*G[:,None,:]).reshape(-1,27),maxdot=best)
            np.savez_compressed(a.output,**ans)
        if v<.5-2e-8:break
        radius=a.radius*(.85**(k//3));cut=.5-2*radius*np.sqrt(27)-2e-6
        ix,ij=np.where(good&(H>cut));u=a0[ij];w=b0[ij];value=H[ix,ij];sym=G[ix];e,f=np.where(q>cut)
        if a.cuts:
            ii=np.lexsort((-q[e,f],e));cnt=np.bincount(e,minlength=n);start=np.repeat(np.cumsum(cnt)-cnt,cnt)
            ind=ii[np.arange(len(ii))-start<a.cuts];e,f=e[ind],f[ind]
            ids=np.unique(np.r_[e*nf+f,np.fromiter(extra,'i8')]);e,f=ids//nf,ids%nf
        h1=sym*P[w]-value[:,None]*P[u];h2=sym*P[u]-value[:,None]*P[w];ee=F[f]-q[e,f,None]*P[e]
        j=np.arange(len(u));i=np.arange(len(u),len(u)+len(e));ne=len(j)+len(i)
        if not ne:break
        M=coo_matrix((np.r_[h1.ravel(),h2.ravel(),ee.ravel(),np.ones(ne)],
            (np.r_[np.repeat(j,27),np.repeat(j,27),np.repeat(i,27),np.arange(ne)],
             np.r_[(u[:,None]*27+d).ravel(),(w[:,None]*27+d).ravel(),(e[:,None]*27+d).ravel(),np.full(ne,n*27)])),shape=(ne,n*27+1)).tocsr()
        fit=linprog(np.r_[np.zeros(n*27),-1.],A_ub=M,b_ub=.5-np.r_[value,q[e,f]],bounds=[(-radius,radius)]*(n*27)+[(None,None)],method=a.method,
                    options={'threads':1,'time_limit':float(a.seconds),'primal_feasibility_tolerance':1e-8})
        print(json.dumps(dict(round=k,peak=v,movable=n,guard=len(e),peer=len(u),linear_margin=float(-fit.fun) if fit.success else None)),flush=True)
        if fit.success:
            delta=fit.x[:-1].reshape(n,27);ok=False
            for s in (1.,.51,.22,.07):
                W=unit(P+s*delta)
                v1,h1,q1=scan(W)
                if v1<v-1e-9:P=W;ok=True;break
                if s==1. and a.cuts:
                    ii,jj=np.where(q1>.4999999);extra.update((ii*nf+jj).tolist())
            if not ok and not a.cuts:break


if __name__=='__main__':main()
