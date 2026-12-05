"""Sparse tangent minimax polish for radially staggered projection seams."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from refit import unit


def bound(A,Y,F,C,i,j,d):
    b=np.sqrt(1-A*A);U=(Y@Y.T)[i,j];raw=d*A[i]*A[j]+abs(U)*b[i]*b[j]
    Z=Y@C.T;guard=F*A[:,None]+abs(Z)*b[:,None]
    return max(raw.max(),guard.max()),U,Z,raw,guard


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('iterate',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--radius',type=float,default=.008);p.add_argument('--rounds',type=int,default=5)
    p.add_argument('--seconds',type=int,default=50);p.add_argument('--band',type=float,default=.007)
    p.add_argument('--method',choices=('highs','highs-ds','highs-ipm'),default='highs');a=p.parse_args()
    x=np.load(a.stock);w=np.load(a.iterate);assert str(w['scope'])=='relaxed' and bool(w['paired'])
    Y=w['residual'];s=w['sites'];g=w['groups'];A=w['alpha'];A=A[g] if len(A)==len(s) else A
    n=len(Y);gsite=s[g];i,j=np.triu_indices(n,1);q=x['graph'][gsite[i],gsite[j]].astype(float)/64
    K=x['K'];J=x['J'];W=x['projection'];C=np.r_[np.pad(x['heavy_resid'],((0,0),(0,3))),x['poles'][:,K]]/np.sqrt(128.)
    P=x['heavy_max'][gsite];F=np.c_[P,np.zeros((n,len(x['poles'])))]/(8*np.sqrt(128.))
    W0=W[s]/8
    if 'centres' in w.files:
        W0=w['centres'];q=(W0@W0.T)[g[i],g[j]];floor=x['clean_floor']/np.sqrt(128.)
        C,h=np.unique(floor[:,K],axis=0,return_inverse=True);h=h.ravel()
        raw=W0@floor[:,J].T;P=np.empty((len(s),len(C)))
        for j0 in range(len(C)):P[:,j0]=raw[:,h==j0].max(1)
        F=P[g]
    best=2.;R=np.arange(12)
    for r in range(a.rounds):
        value,U,Z,peer,guard=bound(A,Y,F,C,i,j,q)
        if value<best:
            best=value;X=np.zeros((n,27));X[:,J]=W0[g]*A[:,None];X[:,K]=Y*np.sqrt(1-A*A)[:,None]
            p=X.copy();p[:,K]*=-1
            data={k:w[k] for k in ('sites','groups','counts','scope','keep','paired')}
            np.savez_compressed(a.output,**data,xyz=np.r_[X,p],peak=best,alpha=A,residual=Y,centres=W0)
        if best<.5-2e-8:break
        radius=a.radius*(.85**r);lim=.5-max(a.band,1.4*radius+max(0.,value-.5));B=np.sqrt(1-A*A)
        keep=peer>lim;ii,jj,uu,c=i[keep],j[keep],U[keep],q[keep];sg=np.sign(uu);v=abs(uu)
        norm=B[ii]*B[jj]*sg
        du=(Y[jj]-uu[:,None]*Y[ii])*norm[:,None];dv=(Y[ii]-uu[:,None]*Y[jj])*norm[:,None]
        Du=np.c_[du,c*A[jj]-A[ii]*B[jj]*v/B[ii]];Dv=np.c_[dv,c*A[ii]-A[jj]*B[ii]*v/B[jj]]
        u,j0=np.where(guard>lim);dot=Z[u,j0];sg=np.sign(dot)
        d0=(C[j0]-dot[:,None]*Y[u])*(B[u]*sg)[:,None]
        G=np.c_[d0,F[u,j0]-abs(dot)*A[u]/B[u]]
        m0,m1=len(ii),len(u);pp=np.arange(m0);gg=np.arange(m1)+m0
        rr=np.r_[np.repeat(pp,12),np.repeat(pp,12),np.repeat(gg,12),np.arange(m0+m1)]
        cc=np.r_[(12*ii[:,None]+R).ravel(),(12*jj[:,None]+R).ravel(),(12*u[:,None]+R).ravel(),np.full(m0+m1,12*n)]
        dq=np.r_[Du.ravel(),Dv.ravel(),G.ravel(),np.ones(m0+m1)]
        L=coo_matrix((dq,(rr,cc)),shape=(m0+m1,12*n+1)).tocsr()
        ans=linprog(np.r_[np.zeros(12*n),-1.],A_ub=L,b_ub=.5-np.r_[peer[keep],guard[u,j0]],
                    bounds=[(-radius,radius)]*(12*n)+[(None,None)],method=a.method,
                    options=dict(time_limit=a.seconds,threads=1,primal_feasibility_tolerance=1e-8))
        print(json.dumps(dict(round=r,input_worst_dot=float(value),pairs=m0,guards=m1,solver=ans.status,
                              tangent_margin=-ans.fun if ans.success else None)),flush=True)
        if not ans.success:break
        d=ans.x[:-1].reshape(n,12);taken=False
        for rat in (1.,.55,.30,.15,.07):
            a0=A+rat*d[:,-1];y0=unit(Y+rat*d[:,:11]);f0,*_=bound(a0,y0,F,C,i,j,q)
            if f0<value:
                A,Y=a0,y0;taken=True;break
        if not taken:break


if __name__=='__main__':main()
