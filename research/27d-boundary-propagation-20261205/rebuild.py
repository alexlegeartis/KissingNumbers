"""Move 8D anchor directions and free the pure layers in a reverse-carrier rebuild."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import multiprocessing as mp
import numpy as np
from scipy.optimize import minimize
import reverse


def init(a):
    global A,DATA,PROJ,FRAME,I,K,FH,FK,NF
    A=a
    with np.load(a.stock) as z:DATA={n:z[n] for n in z.files}
    I=DATA['I'];K=DATA['K'];PROJ=DATA['centre'];FRAME=DATA['frames'];F=DATA['floor']
    if a.thin:
        h=(F[:,I].astype('i4')**2).sum(1);F=F[h!=128]
    if a.keep_bw:F=np.r_[F,DATA['bw']]
    NF=len(F);V=F.astype('f8')/np.sqrt(128.);FH=np.ascontiguousarray(V[:,I]);FK=np.ascontiguousarray(V[:,K])


def fit(job):
    k,sites,seed,path=job;a=A;rng=np.random.default_rng(seed);nc=len(sites);r=a.count//2;n=nc*r
    J=np.repeat(np.arange(nc),r);i,j=np.triu_indices(n,1);u,v=J[i],J[j]
    W0=PROJ[sites].astype('f8')/8
    if a.new_angles:
        # Do not constrain the centre to remain parallel to a Leech row.
        W0=reverse.unit(.85*W0+rng.normal(0,.18,W0.shape))
    if path:
        z=np.load(path);P=z['xyz'][:len(z['xyz'])//2];r0=len(P)//nc;P=P.reshape(nc,r0,27)[:,:r].reshape(-1,27)
        z0=reverse.unit(P[:,K]);t0=np.linalg.norm(P[:,I],axis=1)
    else:
        z0=reverse.unit(np.concatenate([reverse.seed_frame(FRAME[x]/8,r,seed+7*x) for x in sites])+rng.normal(0,.051,(n,19)))
        t0=np.full(n,np.sqrt(a.start/2))
    q=np.r_[z0.ravel(),W0.ravel(),t0]
    width=a.drift
    bnds=[(None,None)]*(n*19)+list(zip((W0-width).ravel(),(W0+width).ravel()))+[(.26,.699)]*n
    active=[set() for _ in range(nc)];hist=[];best=2.

    def decode(q):
        z=q[:n*19].reshape(n,19);ns=np.linalg.norm(z,axis=1);z=z/ns[:,None]
        w=q[n*19:-n].reshape(nc,8);ms=np.linalg.norm(w,axis=1);w=w/ms[:,None]
        t=q[-n:];l=np.sqrt(1-t*t);return z,ns,w,ms,t,l

    trade=np.zeros(len(i),bool)
    for turn in range(a.rounds+1):
        z,ns,w,ms,t,l=decode(q)
        peer=(w@w.T)[u,v]*t[i]*t[j]+abs((z@z.T)[i,j])*l[i]*l[j]
        trade|=peer>.445;mx=-1.
        ph=FH@w.T
        for k0 in range(nc):
            at=slice(k0*r,(k0+1)*r);d=abs(z[at]@FK.T)*l[at,None]+t[at,None]*ph[:,k0][None,:]
            h=d.max(0);mx=max(mx,float(h.max()));hot=np.flatnonzero(h>.475)
            if len(hot)>a.guard_cap:hot=hot[np.argsort(h[hot])[-a.guard_cap:]]
            active[k0].update(hot.tolist())
        peak=max(mx,float(peer.max()));hist.append([peak,mx,float(peer.max()),sum(map(len,active))])
        if peak<best:
            best=peak;R=np.zeros((n,27));R[:,I]=t[:,None]*w[J];R[:,K]=l[:,None]*z
            T=R.copy();T[:,K]*=-1
            np.savez_compressed(a.output/f'new{k}.npz',xyz=np.r_[R,T],rows=sites,keep_bw=a.keep_bw,thin=a.thin,
                                maxdot=best,anchor_drift=np.linalg.norm(w-W0,axis=1),scaffold=NF)
        if peak<.5-2e-8 or turn==a.rounds:break
        li=i[trade];lj=j[trade];uu=u[trade];vv=v[trade];gg=[np.array(sorted(f),dtype='i4') for f in active]
        EH=[FH[p] for p in gg];EK=[FK[p] for p in gg]

        def loss(q):
            z,ns,w,ms,t,l=decode(q);eta=(w@w.T)[uu,vv];uv=(z@z.T)[li,lj];sg=np.sign(uv);ab=abs(uv)
            d=np.maximum(0,eta*t[li]*t[lj]+ab*l[li]*l[lj]-.499955);p0=(d*57)**4
            val=np.dot(d*d,1+p0);e=2*d*(1+3*p0)
            b=np.zeros((n,n));b[li,lj]=e*l[li]*l[lj]*sg;b+=b.T;g=b@z
            c=np.bincount(li,weights=e*(eta*t[lj]-ab*t[li]*l[lj]/l[li]),minlength=n)
            c+=np.bincount(lj,weights=e*(eta*t[li]-ab*t[lj]*l[li]/l[lj]),minlength=n)
            aw=np.zeros((nc,nc));np.add.at(aw,(uu,vv),e*t[li]*t[lj]);aw+=aw.T;gw=aw@w
            for k0 in range(nc):
                k=slice(k0*r,(k0+1)*r);p=EH[k0]@w[k0];d=z[k]@EK[k0].T;sig=np.sign(d);d=abs(d)
                delta=np.maximum(0,t[k,None]*p+l[k,None]*d-.499955);p1=(delta*57)**4
                val+=(delta*delta*(1+p1)).sum();u0=2*delta*(1+3*p1)
                g[k]+=(u0*l[k,None]*sig)@EK[k0]
                c[k]+=(u0*(p-(t[k]/l[k])[:,None]*d)).sum(1)
                gw[k0]+=(u0.T@t[k])@EH[k0]
            g=(g-(g*z).sum(1,keepdims=True)*z)/ns[:,None];gw=(gw-(gw*w).sum(1,keepdims=True)*w)/ms[:,None]
            return val,np.r_[g.ravel(),gw.ravel(),c]
        opt=minimize(loss,q,jac=True,method='L-BFGS-B',bounds=bnds,options={'maxiter':a.iters,'gtol':3e-9,'ftol':1e-16,'maxcor':18});q=opt.x
    return dict(job=k,sites=sites.tolist(),number=n*2,scaffold=NF,best=best,history=hist)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--thin',action='store_true');p.add_argument('--keep-bw',action='store_true');p.add_argument('--new-angles',action='store_true')
    p.add_argument('--count',type=int,default=48);p.add_argument('--rows',type=int,default=8);p.add_argument('--drift',type=float,default=.29)
    p.add_argument('--seed',type=int,default=38410);p.add_argument('--trials',type=int,default=10);p.add_argument('--workers',type=int,default=10)
    p.add_argument('--rounds',type=int,default=10);p.add_argument('--iters',type=int,default=450);p.add_argument('--guard-cap',type=int,default=6300)
    p.add_argument('--start',type=float,default=.67);p.add_argument('--warm',type=Path);a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True);init(a)
    rng=np.random.default_rng(a.seed);work=[]
    files=sorted(a.warm.glob('*.npz')) if a.warm else []
    for k in range(a.trials):
        f=None
        if files:
            f=files[k%len(files)];x=np.load(f);s=x['rows'];assert a.count<=len(x['xyz'])//len(s)
        else:
            x=int(rng.integers(len(PROJ)));s=np.r_[x,rng.choice(np.flatnonzero(PROJ@PROJ[x]==48),a.rows-1,replace=False)]
        work.append((k,s,a.seed+1733*k,f))
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as E:
        for w in E.map(fit,work):print(json.dumps(w),flush=True)

if __name__=='__main__':main()
