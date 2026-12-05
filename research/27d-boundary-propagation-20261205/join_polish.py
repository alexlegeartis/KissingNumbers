"""Sparse tangent minimax on all relative phases of a nearly joined module."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import reverse


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path);p.add_argument('fit',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--rounds',type=int,default=18);p.add_argument('--radius',type=float,default=.0025);p.add_argument('--cuts',type=int,default=0);a=p.parse_args()
    Z=np.load(a.fit);a.keep_bw=bool(Z['keep_bw']);R,inv=reverse.init(a);D=np.load(a.source)
    I=D['I'];K=D['K'];sites=Z['anchors'];S=Z['orbit'];sg=S[:,K];ng=len(sg)
    singles=bool(Z.get('singleton',False));nc=len(sites);F=Z['xyz'];o=1 if singles else 2;n=len(F)//(ng*o);yy=F[:n]
    sizes=Z.get('sizes',np.full(nc,n//nc));ii=np.repeat(np.arange(nc),sizes)
    C=D['centre'][sites].astype('f8')/8;c=((C[None,:,:]*S[:,None,I])@C.T)[:,ii[:,None],ii[None,:]]
    off=np.cumsum(np.r_[0,sizes]);u,v=np.triu_indices(n);good=np.ones((ng,len(u)),bool);good[0]=u!=v
    pp=np.full((len(R),nc),-2.);np.maximum.at(pp,inv,reverse.PROJ_H@C.T)
    h=np.linalg.norm(yy[:,I],axis=1);y=reverse.unit(yy[:,K]);best=2.;extra=np.arange(20)
    def data(y,h):
        b=np.sqrt(1-h*h);z=((y[None,:,:]*sg[:,None,:])@y.T)[:,u,v]
        f=c[:,u,v]*h[u]*h[v]+(z if singles else abs(z))*b[u]*b[v]
        out=[]
        for k in range(nc):
            at=slice(off[k],off[k+1]);dy=y[at]@R.T;ex=h[at,None]*pp[:,k]+b[at,None]*abs(dy);out.append((dy,ex))
        q=max(float(f[good].max()),max(float(ex.max()) for _,ex in out));return q,z,f,b,out

    for k in range(a.rounds):
        m,z,f,b,out=data(y,h)
        if m<best:
            best=m;A=np.zeros((n,27));A[:,I]=C[ii]*h[:,None];A[:,K]=y*b[:,None];B=A.copy();B[:,K]*=-1
            xyz=(A if singles else np.r_[A,B])[None,:,:]*S[:,None,:]
            np.savez_compressed(a.output,xyz=xyz.reshape(-1,27),orbit=S,anchors=sites,sizes=sizes,singleton=singles,keep_bw=a.keep_bw,maxdot=best)
        if m<.5-2e-8:break
        cutoff=m-.006 if k<5 else m-.008;rad=a.radius*(.85**(k//4))
        rr,ss=np.where(good&(f>cutoff));i=u[ss];j=v[ss];j0=np.arange(len(i));d0=z[rr,ss];s=1 if singles else np.sign(d0);cc=c[rr,i,j]
        d1=(sg[rr]*y[j]-d0[:,None]*y[i])*(s*b[i]*b[j])[:,None];d2=(sg[rr]*y[i]-d0[:,None]*y[j])*(s*b[i]*b[j])[:,None]
        h1=cc*h[j]-s*d0*h[i]*b[j]/b[i];h2=cc*h[i]-s*d0*h[j]*b[i]/b[j]
        row=[np.repeat(j0,20),np.repeat(j0,20)];col=[(i[:,None]*20+extra).ravel(),(j[:,None]*20+extra).ravel()]
        val=[np.c_[d1,h1].ravel(),np.c_[d2,h2].ravel()];rhs=[m-f[rr,ss]];nr=len(i)
        for t,(d,ex) in enumerate(out):
            l,g=np.where(ex>cutoff)
            if a.cuts:
                ix=np.lexsort((-ex[l,g],l));cnt=np.bincount(l,minlength=ex.shape[0]);start=np.repeat(np.cumsum(cnt)-cnt,cnt)
                sub=ix[np.arange(len(ix))-start<a.cuts];l,g=l[sub],g[sub]
            i0=l+off[t];dv=d[l,g];p=pp[g,t];sigma=np.sign(dv)
            dp=(R[g]-dv[:,None]*y[i0])*(sigma*b[i0])[:,None];tp=p-h[i0]*abs(dv)/b[i0]
            row.append(np.repeat(np.arange(nr,nr+len(l)),20));col.append((i0[:,None]*20+extra).ravel());val.append(np.c_[dp,tp].ravel());rhs.append(m-ex[l,g]);nr+=len(l)
        row.append(np.arange(nr));col.append(np.full(nr,n*20));val.append(np.ones(nr))
        M=coo_matrix((np.concatenate(val),(np.concatenate(row),np.concatenate(col))),shape=(nr,n*20+1)).tocsr()
        fit=linprog(np.r_[np.zeros(n*20),-1.],A_ub=M,b_ub=np.concatenate(rhs),bounds=[(-rad,rad)]*(n*20)+[(0,None)],method='highs-ds',
                    options={'threads':1,'time_limit':14.,'primal_feasibility_tolerance':1e-8})
        print(json.dumps(dict(round=k,count=len(F),peak=m,constraints=nr,step=float(-fit.fun) if fit.success else None)),flush=True)
        if not fit.success:continue
        dx=fit.x[:-1].reshape(n,20);win=False
        for scale in [1.,.51,.22,.07]:
            y1=reverse.unit(y+scale*dx[:,:19]);h1=h+scale*dx[:,19]
            if data(y1,h1)[0]<m-5e-9:y,h=y1,h1;win=True;break
        if not win:break

if __name__=='__main__':main()
