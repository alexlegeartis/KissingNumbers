"""Reoptimize a rationally movable core and variable-population quotient together."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
from pathlib import Path
import multiprocessing as mp
import sys
import numpy as np
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'27d-boundary-propagation-20261205'))
from reverse import seed_frame,unit
from multi_orbit import joint
from hinge import parts


def init(a):
    global A,DATA,I,J,K,H,P,FR,SG,U0,S0,R,IV,FH,MH,MJ,MT,O,TS
    A=a
    with np.load(a.stock) as d:DATA={n:d[n] for n in d.files}
    F,I,J,H,g=parts(DATA);K=DATA['K'];P=DATA['centre'];FR=DATA['frames'];
    with np.load(a.warm) as z:
        SG=z.get('orbit',z.get('phase'));S0=z.get('anchors',z.get('sites',np.empty(0,'i4')))
        if not len(S0):S0=np.array([int(z['anchor'])])
        W=z['xyz'] if 'xyz' in z.files else unit(z['rays'].astype('f8'))
        if bool(z.get('singleton',False)) and 'sizes' in z.files:
            qt=z['sizes'];off=np.r_[0,np.cumsum(qt)];U0=[W[off[i]:off[i+1]] for i in range(len(S0))]
        else:
            Z=W[:len(W)//len(SG)];n=len(Z)//(2*len(S0));U0=[np.r_[Z[i*n:(i+1)*n],Z[(i+len(S0))*n:(i+1+len(S0))*n]] for i in range(len(S0))]
    O=np.asarray(a.axes).reshape(-1,2)[:,0];TS=np.asarray(a.axes).reshape(-1,2)[:,1];assert len(O)>=2
    assert np.array_equal(SG[:,I[O]],SG[:,24+TS])
    ids=np.flatnonzero(((H==0)|(abs(H)==4)).all(1)&(H[:,np.setdiff1d(np.arange(8),O)]==0).all(1));assert len(ids)==2*len(O)*(len(O)-1)
    rm=g[ids].ravel();yes=np.ones(len(F),bool);yes[rm]=False
    core=F[yes].astype('f8')/np.sqrt(128.);FH=np.ascontiguousarray(core[:,I]);r=core[:,K];sc=np.sign(r[np.arange(len(r)),(r!=0).argmax(1)]);sc[sc==0]=1
    # The unrotated portion is symmetric in the entire residual subspace.
    R,IV=np.unique(r*sc[:,None],axis=0,return_inverse=True);IV=IV.ravel()
    M=F[rm].astype('f8')/np.sqrt(128.);MH=np.ascontiguousarray(M[:,I]);MJ=np.ascontiguousarray(M[:,J]);MT=np.zeros((len(M),3));MT[:,TS]=M[:,I[O]]


def fit(job):
    a=A;rng=np.random.default_rng(a.seed+5269*job);pa=a.counts;sites=S0.tolist();sg=SG;ng=len(sg);sgI=sg[:,I];sgK=np.ascontiguousarray(sg[:,K].astype('f8'))
    def key(x):return min(tuple(y) for y in P[x]*sgI)
    pool=np.flatnonzero(np.count_nonzero(P,axis=1)==8);pool=rng.permutation(pool)
    old={key(k) for k in sites};
    while len(sites)<len(pa):
        h=(P[pool,None,:]*sgI)@P[sites].T;w=(h>=48).sum((1,2))
        for k in pool[np.argsort(w,kind='stable')]:
            v=key(k)
            if v not in old:sites.append(int(k));old.add(v);break
    x=P[sites].astype('f8')/8;nc=len(sites);r0=list(pa)
    weights=np.full((len(R),nc),-2.)
    np.maximum.at(weights,IV,FH@x.T);aH=MH@x.T
    e0=[];e1=[]
    for i,r in enumerate(r0):
        if i<len(U0):
            W=U0[i];Y=unit(W[:,K]);t=np.linalg.norm(W[:,I],axis=1)
            if r<len(Y):
                k=rng.choice(len(Y),r,replace=False);Y=Y[k];t=t[k]
            elif r>len(Y):
                z=unit(rng.standard_normal((r-len(Y),19)));Y=np.r_[Y,z];t=np.r_[t,np.full(len(z),.53)]
        else:
            q=r//2;Y=seed_frame(FR[sites[i]]/8,q,a.seed+37*sites[i]);Y=np.r_[Y,-Y]
            if r%2:Y=np.r_[Y,unit(rng.standard_normal((1,19)))];
            t=np.full(r,.57)
        e0.append(unit(Y+rng.normal(0,a.noise,Y.shape)));e1.append(t)
    phi=np.clip(a.angle+(job%4-1.5)*a.angle_jitter,a.angle_min,a.angle_max) if not a.control else 0.
    peak=2.;best_n=0;best=None;hist=[]

    for epoch in range(a.transfers+1):
        edges=np.r_[0,np.cumsum(r0)];n=int(edges[-1]);p=np.repeat(np.arange(nc),r0);V=np.r_[np.concatenate(e0).ravel(),np.concatenate(e1),phi]
        i,j=np.triu_indices(n);good=np.ones((ng,len(i)),bool);good[0]=i!=j
        H=((x[None,:,:]*sgI[:,None,:])@x.T)[:,p[i],p[j]];active=np.zeros_like(good)
        extern=[set() for _ in sites];mobile=[set() for _ in sites];
        prev=2.;pressure=np.zeros(n);cage=(a.angle_min,a.angle_max) if not a.control else (0.,0.)
        bounds=[(None,None)]*(n*19)+[(.26,.699)]*n+[cage]

        def decode(v):
            Y=v[:n*19].reshape(n,19);ns=np.linalg.norm(Y,axis=1);t=v[n*19:-1];return Y/ns[:,None],ns,t,np.sqrt(1-t*t),v[-1]

        for it in range(a.rounds+1):
            Y,ns,t,b,ang=decode(V);snap=Fraction(float(np.tan(ang/2))).limit_denominator(2500);rtheta=float(2*np.arctan(float(snap)))
            cosa,sina=np.cos(rtheta),np.sin(rtheta)
            pv=H*t[i]*t[j]+((Y[None,:,:]*sgK[:,None,:])@Y.T)[:,i,j]*b[i]*b[j]
            active|=good&(pv>.455);peer=float(pv[good].max());guard=0.;warp=0.;pressure[:]=0
            dev=np.maximum(0,(pv-.5)*good);pressure+=np.bincount(i,weights=dev.max(0)**2,minlength=n)+np.bincount(j,weights=dev.max(0)**2,minlength=n)
            for k in range(nc):
                sl=slice(edges[k],edges[k+1]);v=abs(Y[sl]@R.T)*b[sl,None]+t[sl,None]*weights[:,k]
                y=Y[sl];f=(y[:,:16]@MJ.T+y[:,16:]@MT.T*sina)*b[sl,None]+cosa*t[sl,None]*aH[:,k]
                guard=max(guard,float(v.max()));warp=max(warp,float(f.max()));pressure[sl]+=np.maximum(0,v-.5).max(1)**2+np.maximum(0,f-.5).max(1)**2
                w=v.max(0);ind=np.flatnonzero(w>.47)
                if len(ind)>a.guard_cap:ind=ind[np.argsort(w[ind])[-a.guard_cap:]]
                extern[k].update(ind.tolist());mobile[k].update(np.flatnonzero(f.max(0)>.45).tolist())
            m=max(peer,guard,warp);hist.append([epoch,it,m,peer,guard,warp,cosa,n])
            if m<peak:
                peak=m;best_n=n;best=dict(Y=Y.copy(),t=t.copy(),ang=ang,counts=r0.copy())
                Z=np.zeros((n,27));Z[:,I]=x[p]*t[:,None];Z[:,K]=Y*b[:,None]
                xyz=(Z[None,:,:]*sg[:,None,:]).reshape(-1,27)
                np.savez_compressed(a.output/f'moving{job}.npz',xyz=xyz,orbit=sg,anchors=sites,sizes=r0,phase=sg,
                                    axes=a.axes,angles=[snap.denominator,snap.numerator],singleton=True,
                                    maxdot=m,keep_bw=False)
            if m<.5-2e-8 or it==a.rounds:break
            go,z=np.where(active);ii=i[z];jj=j[z];cc=H[go,z]
            ix=[np.asarray(sorted(v),'i4') for v in extern];iz=[np.asarray(sorted(v),'i4') for v in mobile]
            D=[R[v] for v in ix];Q=[weights[v,l] for l,v in enumerate(ix)];B=[MJ[v] for v in iz];L=[MT[v] for v in iz];A0=[aH[v,l] for l,v in enumerate(iz)];
            def loss(v):
                Y,ns,t,b,ang=decode(v);cs,ss=np.cos(ang),np.sin(ang);g=np.zeros_like(Y);gh=np.zeros(n);gphi=0.
                loss=joint(Y,t,b,gh,g,sgK,ii,jj,go,cc,True,a.scale)
                for j0 in range(nc):
                    s=slice(edges[j0],edges[j0+1]);y=Y[s];hh=t[s,None];bb=b[s,None];d=y@D[j0].T;dd=abs(d)
                    v=np.maximum(0,bb*dd+hh*Q[j0]-.49996);pulse=(v*a.scale)**4;u=2*v*(1+3*pulse)
                    loss+=(v*v*(1+pulse)).sum();g[s]+=(u*bb*np.sign(d))@D[j0];gh[s]+=(u*(Q[j0]-dd*hh/bb)).sum(1)
                    z=y[:,:16]@B[j0].T;tail=y[:,16:]@L[j0].T;da=z+ss*tail;p0=A0[j0]
                    v=np.maximum(0,bb*da+hh*cs*p0-.49996);w=(v*a.scale)**4;u=2*v*(1+3*w)
                    loss+=(v*v*(1+w)).sum();jB=u*bb;g[s,:16]+=jB@B[j0];g[s,16:]+=ss*(jB@L[j0]);gh[s]+=(u*(cs*p0-hh*da/bb)).sum(1)
                    gphi+=(u*(cs*bb*tail-ss*hh*p0)).sum()
                g=(g-(g*Y).sum(1,keepdims=True)*Y)/ns[:,None];return loss,np.r_[g.ravel(),gh,gphi]
            out=minimize(loss,V,jac=True,method='L-BFGS-B',bounds=bounds,options={'maxiter':a.iters,'gtol':3e-9,'ftol':1e-16,'maxcor':17});V=out.x
        if peak<.5-2e-8 or epoch==a.transfers:break
        Y,ns,t,b,phi=decode(V);stress=np.array([pressure[edges[k]:edges[k+1]].mean() if r0[k]>a.minimum else -1. for k in range(nc)])
        if stress.max()<0:break
        sender=int(np.argmax(stress));stress2=np.array([pressure[edges[k]:edges[k+1]].mean() if r0[k]<a.maximum and k!=sender else 2. for k in range(nc)])
        if stress2.min()>=2:break
        receiver=int(np.argmin(stress2));e0=[Y[edges[k]:edges[k+1]].copy() for k in range(nc)];e1=[t[edges[k]:edges[k+1]].copy() for k in range(nc)]
        k=int(np.argmax(pressure[edges[sender]:edges[sender+1]]));e0[sender]=np.delete(e0[sender],k,0);e1[sender]=np.delete(e1[sender],k)
        y=unit(rng.standard_normal((1,19)));e0[receiver]=np.r_[e0[receiver],y];e1[receiver]=np.r_[e1[receiver],.55]
        r0[sender]-=1;r0[receiver]+=1
    return dict(job=job,sites=sites,angle=best['ang'] if best else None,count=best_n*ng,counts=(best['counts'] if best else r0),peak=peak,history=hist)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('warm',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--axes',nargs='+',type=int,default=[0,0,3,1,4,2]);p.add_argument('--counts',nargs='+',type=int,default=[48,52,48,50]);
    p.add_argument('--angle',type=float,default=.56);p.add_argument('--angle-min',type=float,default=.18);p.add_argument('--angle-max',type=float,default=1.10)
    p.add_argument('--noise',type=float,default=.035);p.add_argument('--angle-jitter',type=float,default=.043)
    p.add_argument('--seed',type=int,default=19043);p.add_argument('--trials',type=int,default=8);p.add_argument('--workers',type=int,default=8)
    p.add_argument('--rounds',type=int,default=10);p.add_argument('--iters',type=int,default=390);p.add_argument('--guard-cap',type=int,default=4800)
    p.add_argument('--transfers',type=int,default=3);p.add_argument('--minimum',type=int,default=36);p.add_argument('--maximum',type=int,default=64)
    p.add_argument('--scale',type=float,default=92.);p.add_argument('--control',action='store_true');a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True);init(a)
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as E:
        for v in E.map(fit,range(a.trials)):print(json.dumps(v),flush=True)


if __name__=='__main__':main()
