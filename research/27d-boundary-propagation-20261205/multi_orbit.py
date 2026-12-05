"""Join several independent, exactly repeatable reverse-carrier templates."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import multiprocessing as mp
import numpy as np
from numba import njit
from scipy.optimize import minimize
import reverse


@njit(cache=True)
def joint(y,h,l,gh,gy,sign,pi,pj,GI,C,signed,scale):
    loss=0.
    for k in range(len(pi)):
        i=pi[k];j=pj[k];p=GI[k];c=C[k];a=0.
        for f in range(y.shape[1]):a+=y[i,f]*y[j,f]*sign[p,f]
        d=a if signed else abs(a)
        v=c*h[i]*h[j]+d*l[i]*l[j]-.499965
        if v>0:
            h0=(scale*v)**4;loss+=v*v*(1+h0);u0=2*v*(1+3*h0);du=u0*l[i]*l[j]*(1 if signed or a>=0 else -1)
            gh[i]+=u0*(c*h[j]-d*h[i]*l[j]/l[i]);gh[j]+=u0*(c*h[i]-d*h[j]*l[i]/l[j])
            for f in range(y.shape[1]):
                dj=du*sign[p,f];gy[i,f]+=dj*y[j,f];gy[j,f]+=dj*y[i,f]
    return loss


def init(a):
    global A,DATA,PROJ,FRAME,I,K,R,INV,WARM,LOW
    A=a;a.source=a.stock
    with np.load(a.stock) as q:DATA={n:q[n] for n in q.files}
    I=DATA['I'];K=DATA['K'];PROJ=DATA['centre'];FRAME=DATA['frames'];R,INV=reverse.init(a)
    WARM=[]
    paths=[a.warm] if a.warm.is_file() else sorted(a.warm.glob('*.npz'))
    for path in paths:
        with np.load(path) as z:
            if z.get('maxdot',0)<a.warm_limit and not bool(z.get('singleton',False)):
                sites=z.get('anchors',z.get('sites',np.empty(0,'i4')))
                if not len(sites):sites=np.array([int(z.get('anchor',-1))])
                group=z.get('orbit',z.get('phase',np.empty((0,27),'i2')))
                if not len(group) or int(sites[0])<0:continue
                L=z['xyz'] if 'xyz' in z.files else reverse.unit(z['rays'].astype('f8'))
                r,left=divmod(len(L),len(sites)*len(group)*2)
                if left:continue
                WARM.append((sites.tolist(),group,L[:len(sites)*r].reshape(len(sites),r,27)))
    assert WARM
    LOW=[]
    for d in a.low or []:
        for path in sorted(d.glob('*.npz')):
            with np.load(path) as z:
                if z['maxdot']<.5:
                    pts=z['xyz'][:int(z['source_rows'])];LOW.append((int(z['anchor']),z['orbit'],pts))


def fit(k):
    a=A;r=a.count//2;sites0,sg,initial=WARM[k%len(WARM)];s=sites0[0];ng=len(sg);rng=np.random.default_rng(a.seed+6473*k)
    signed=bool(a.mixed or a.free_signs)
    P0=PROJ[s];sgI=sg[:,I];sgK=np.ascontiguousarray(sg[:,K].astype('f8'))
    pool=np.flatnonzero(np.count_nonzero(PROJ,axis=1)==8)
    if a.same_type:pool=pool[(abs(PROJ[pool])==abs(P0)).all(1)]
    def key(x):return min(tuple(y) for y in PROJ[x]*sgI)
    used={key(x) for x in sites0};sites=sites0.copy();candidate=rng.permutation(pool)
    if a.weak_later:
        profile=(PROJ[candidate,None,:]*sgI)@PROJ[sites0].T
        penalty=(profile>=48).sum(axis=(1,2))
        candidate=candidate[np.argsort(penalty,kind='stable')]
    for c in candidate:
        if len(sites)==a.anchors:break
        j=key(c)
        if j in used:continue
        used.add(j);sites.append(int(c))
        if len(sites)==a.anchors:break
    assert len(sites)==a.anchors
    h0=np.linalg.norm(initial[0,:r][:,I],axis=1);z0=reverse.unit(initial[0,:r][:,K]);assert len(z0)==r
    seed=[reverse.unit(k[:r][:,K]) for k in initial];t=[np.linalg.norm(k[:r][:,I],axis=1) for k in initial]
    for y in sites[len(sites0):]:
        x0=reverse.seed_frame(FRAME[y]/8,r,a.seed+55*y) if k%3==0 else z0.copy()
        if k%3==1:x0[:,:16]=x0[:,:16]@(FRAME[s]/8).T@(FRAME[y]/8)
        if k%3==2:x0[:,:16]*=rng.choice([-1,1],16)
        seed.append(reverse.unit(x0+rng.normal(0,.042,x0.shape)));t.append(h0.copy())
    if signed:
        for i0 in range(len(seed)):
            seed[i0]=np.r_[seed[i0],-seed[i0]];t[i0]=np.tile(t[i0],2)
            if a.free_signs:
                seed[i0]=reverse.unit(seed[i0]+rng.normal(0,a.split_noise,seed[i0].shape))
    if a.mixed:
        cand=[(y,pt) for y,s0,pt in LOW if np.array_equal(s0,sg)]
        if not cand:return dict(job=k,unpaired=True)
        for lo in rng.permutation(len(cand)):
            y,pts=cand[lo];kk=key(y)
            if kk in used:continue
            used.add(kk);sites.append(y);seed.append(reverse.unit(pts[:,K]));t.append(np.linalg.norm(pts[:,I],axis=1))
            if len(sites)>=a.anchors+a.mixed:break
        if len(sites)<a.anchors+a.mixed:return dict(job=k,unpaired=True)
    nc=len(sites);sizes=list(map(len,seed));edges=np.r_[0,np.cumsum(sizes)];n=int(edges[-1]);p=np.repeat(np.arange(nc),sizes)
    x=PROJ[sites].astype('f8')/8
    V=np.r_[np.concatenate(seed).ravel(),np.concatenate(t)]
    lut=(x[None,:,:]*sgI[:,None,:])@x.T
    ci,cj=np.triu_indices(n);good=np.ones((ng,len(ci)),bool);good[0]=ci!=cj
    H=lut[:,p[ci],p[cj]];active=np.zeros_like(good)
    ph=np.full((len(R),nc),-2.)
    np.maximum.at(ph,INV,reverse.PROJ_H@x.T)
    ex=[set() for _ in range(nc)];hist=[];best=2.
    bnds=[(None,None)]*(n*19)+[(.30,.699)]*n

    def decode(v):
        y=v[:n*19].reshape(n,19);ns=np.linalg.norm(y,axis=1);h=v[n*19:];return y/ns[:,None],ns,h,np.sqrt(1-h*h)

    for it in range(a.rounds+1):
        y,ns,h,l=decode(V);co=(y[None,:,:]*sgK[:,None,:])@y.T;prod=co[:,ci,cj];g=H*h[ci]*h[cj]+(prod if signed else abs(prod))*l[ci]*l[cj]
        mx=float(g[good].max());active|=good&(g>.458);pe=-1.
        for j in range(nc):
            at=slice(edges[j],edges[j+1]);d=(abs(y[at]@R.T)*l[at,None]+h[at,None]*ph[:,j]).max(0)
            pe=max(pe,float(d.max()));hot=np.flatnonzero(d>.47)
            if len(hot)>a.guard_cap:hot=hot[np.argsort(d[hot])[-a.guard_cap:]]
            ex[j].update(hot.tolist())
        m=max(mx,pe);hist.append([m,mx,pe,int(active.sum()),sum(map(len,ex))])
        if m<best:
            best=m;Y=np.zeros((n,27));Y[:,I]=h[:,None]*x[p];Y[:,K]=l[:,None]*y;Z=Y.copy();Z[:,K]*=-1
            xyz=(Y if signed else np.r_[Y,Z])[None,:,:]*sg[:,None,:]
            np.savez_compressed(a.output/f'combined{k}.npz',xyz=xyz.reshape(-1,27),orbit=sg,anchors=sites,sizes=sizes,singleton=signed,
                                keep_bw=a.keep_bw,maxdot=best)
        if m<.5-2e-8 or it==a.rounds:break
        z,b=np.where(active);ii=ci[b];jj=cj[b];cc=H[z,b];is0=[np.array(sorted(q),dtype='i4') for q in ex]
        D=[R[q] for q in is0];Q=[ph[q,j] for j,q in enumerate(is0)]
        def fun(v):
            y,ns,h,l=decode(v);gy=np.zeros_like(y);gh=np.zeros(n);f=joint(y,h,l,gh,gy,sgK,ii,jj,z,cc,signed,a.scale)
            for j in range(nc):
                at=slice(edges[j],edges[j+1]);a0=y[at]@D[j].T;d=abs(a0)
                delta=np.maximum(0,d*l[at,None]+h[at,None]*Q[j]-.499965);p0=(delta*a.scale)**4
                f+=(delta*delta*(1+p0)).sum();u=2*delta*(1+3*p0)
                gy[at]+=(u*l[at,None]*np.sign(a0))@D[j]
                gh[at]+=(u*(Q[j]-(h[at]/l[at])[:,None]*d)).sum(1)
            gy=(gy-(gy*y).sum(1,keepdims=True)*y)/ns[:,None]
            return f,np.r_[gy.ravel(),gh]
        z=minimize(fun,V,jac=True,method='L-BFGS-B',bounds=bnds,options={'maxiter':a.iters,'gtol':3e-9,'ftol':1e-16,'maxcor':18});V=z.x
    return dict(job=k,sites=sites,orbits=nc,per_orbit=ng,count=n*ng*(1 if signed else 2),best=best,history=hist)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('warm',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--anchors',type=int,default=4);p.add_argument('--count',type=int,default=42);p.add_argument('--same-type',action='store_true');p.add_argument('--keep-bw',action='store_true')
    p.add_argument('--seed',type=int,default=7511);p.add_argument('--trials',type=int,default=8);p.add_argument('--workers',type=int,default=8)
    p.add_argument('--rounds',type=int,default=12);p.add_argument('--iters',type=int,default=500);p.add_argument('--guard-cap',type=int,default=5500)
    p.add_argument('--mixed',type=int,default=0);p.add_argument('--low',type=Path,nargs='+')
    p.add_argument('--warm-limit',type=float,default=.5);p.add_argument('--scale',type=float,default=58.)
    p.add_argument('--free-signs',action='store_true');p.add_argument('--split-noise',type=float,default=.00065)
    p.add_argument('--weak-later',action='store_true')
    a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True);init(a);assert a.count%2==0
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as E:
        for v in E.map(fit,range(a.trials)):print(json.dumps(v),flush=True)


if __name__=='__main__':main()
