"""Move actual 16D centre directions, refreshing literal Leech guard rows."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from refit import unit


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('iterate',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--clamp',type=float,default=.034);p.add_argument('--rounds',type=int,default=5)
    p.add_argument('--iters',type=int,default=460);p.add_argument('--guard-history',type=int,default=1);a=p.parse_args()
    z=np.load(a.stock);e=np.load(a.iterate);assert str(e['scope'])=='relaxed' and bool(e['paired'])
    sites,p0=e['sites'],e['groups'];l=len(sites);K,J=z['K'],z['J'];n=len(p0);S=z['clean_floor']/np.sqrt(128.)
    C,h=np.unique(S[:,K],axis=0,return_inverse=True);h=h.ravel();H=len(C)
    grp=[np.flatnonzero(h==j) for j in range(H)];T=np.ascontiguousarray(S[:,J].T)
    original=z['projection'][sites]/8;Y=e['residual'];s=e['alpha'];s=s[p0] if len(s)==l else s
    warm=e['centres'] if 'centres' in e.files else original
    steps=np.r_[Y.ravel(),s,warm.ravel()];i,j=np.triu_indices(n,1);u,v=p0[i],p0[j]
    radius=a.clamp
    bounds=[(None,None)]*(n*11)+[(.36,.7069)]*n+list(zip((original-radius).ravel(),(original+radius).ravel()))

    def coords(y):
        z=y[:n*11].reshape(n,11);r=np.linalg.norm(z,axis=1);z=z/r[:,None]
        al=y[n*11:n*12];be=np.sqrt(1-al*al)
        W=y[n*12:].reshape(l,16);w=np.linalg.norm(W,axis=1);W=W/w[:,None]
        return z,r,al,be,W,w

    def guards(W):
        q=W@T;F=np.empty((l,H,16));vals=np.empty((l,H))
        for i,k in enumerate(grp):
            take=q[:,k].argmax(1);actual=k[take];F[:,i]=T[:,actual].T;vals[:,i]=q[np.arange(l),actual]
        return F,vals

    def eval(y):
        z,r,al,be,W,w=coords(y);F,c=guards(W)
        peer=(W@W.T)[u,v]*al[i]*al[j]+abs((z@z.T)[i,j])*be[i]*be[j]
        outside=c[p0]*al[:,None]+abs(z@C.T)*be[:,None]
        return max(peer.max(),outside.max()),peer,outside,F

    def objective(y,L,R,F,scale):
        z,r,al,be,W,w=coords(y)
        p,q=p0[L],p0[R];op=(W@W.T)[p,q];od=(z@z.T)[L,R];sg=np.sign(od);d=abs(od)
        g=np.maximum(0.,op*al[L]*al[R]+d*be[L]*be[R]-.5+.000045);power=(g*scale)**4
        val=np.dot(g*g,1+power);s=2*g*(1+3*power)
        zz=np.zeros((n,n));zz[L,R]=s*sg*be[L]*be[R];zz+=zz.T;dz=zz@z
        hh=np.bincount(p*l+q,weights=s*al[L]*al[R],minlength=l*l).reshape(l,l);dw=(hh+hh.T)@W
        da=np.bincount(L,weights=s*(op*al[R]-d*al[L]*be[R]/be[L]),minlength=n)
        da+=np.bincount(R,weights=s*(op*al[L]-d*al[R]*be[L]/be[R]),minlength=n)
        caps=np.einsum('mphj,pj->mph',F,W)
        d0=caps.argmax(0);qmax=np.take_along_axis(caps,d0[None],axis=0)[0]
        old=F[d0,np.arange(l)[:,None],np.arange(H)[None,:]]
        zu=z@C.T;sig=np.sign(zu);m=abs(zu)
        v0=np.maximum(0,qmax[p0]*al[:,None]+m*be[:,None]-.5+.000045);power=(v0*scale)**4
        val+=np.sum(v0*v0*(1+power));v1=2*v0*(1+3*power)
        dz+=(v1*sig*be[:,None])@C
        da+=(v1*(qmax[p0]-m*(al/be)[:,None])).sum(1)
        cnt=np.zeros((l,H));np.add.at(cnt,p0,v1*al[:,None]);dw+=np.einsum('ph,phj->pj',cnt,old)
        dz=(dz-(dz*z).sum(1)[:,None]*z)/r[:,None];dw=(dw-(dw*W).sum(1)[:,None]*W)/w[:,None]
        return val,np.r_[dz.ravel(),da,dw.ravel()]

    best=2.;history=[]
    for r in range(a.rounds+1):
        m,pv,ex,ho=eval(steps)
        if m<best:
            best=m;Y,Z,A,B,W,Q=coords(steps);V=np.zeros((n,27));V[:,J]=W[p0]*A[:,None];V[:,K]=Y*B[:,None];Y1=V.copy();Y1[:,K]*=-1
            data={k:e[k] for k in ('scope','keep','sites','paired','counts','groups')}
            np.savez_compressed(a.output,**data,xyz=np.r_[V,Y1],residual=Y,alpha=A,centres=W,peak=best)
        print(json.dumps(dict(round=r,maximum=float(m),outside=float(ex.max()),peer=float(pv.max()),
                              outside_over=int((ex>.5).sum()),peer_over=int((pv>.5).sum()))),flush=True)
        if best<.5-2e-8 or r==a.rounds:break
        high=pv>.455 if r==0 else pv>.473
        # Preserve the indicated centres when a moving Leech guard is priced.
        history.append(ho)
        fit=minimize(objective,steps,args=(i[high],j[high],np.stack(history[-a.guard_history:]),[60.,110.,150.][min(r,2)]),jac=True,
                     method='L-BFGS-B',bounds=bounds,options=dict(maxiter=a.iters,maxcor=14,gtol=4e-10,ftol=1e-16))
        steps=fit.x


if __name__=='__main__':main()
