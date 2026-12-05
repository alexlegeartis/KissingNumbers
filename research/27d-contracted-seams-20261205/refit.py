"""Joint signed, unequal-latitude optimization of realistic projection seams."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path
import numpy as np
from scipy.optimize import minimize


def unit(x):return x/np.linalg.norm(x,axis=1,keepdims=True)


def initialize(a):
    global A,DATA,X,S,J,K,W,WB,HM,HG,G,TEMPLATE,NATIVE,NS,OS,BASE
    A=a;DATA=np.load(a.stock)
    X, J, K, W,WB,HM,HG,G,NATIVE,NS,OS=[DATA[k] for k in ('base','J','K','projection','frames','heavy_max','heavy_resid','graph','clean_native','clean_site','old_site')]
    N=np.pad(HG,((0,0),(0,3)));P=DATA['poles'][:,K]
    n=np.r_[N,P];maxd=np.c_[HM,np.zeros((len(W),len(P)),dtype='i1')]
    S=n;HM=maxd;BASE=DATA['clean_floor']
    T=np.load(a.template);TEMPLATE=unit(T['rays'].reshape(-1,11).astype(float)).reshape(32,12,11)


def exterior(sites,scope):
    if scope=='relaxed':
        return S/np.sqrt(128.),HM[sites]/(8*np.sqrt(128.)),np.empty(0,'i4')
    x,loc=(NATIVE,NS) if scope=='clean' else (X,OS)
    keep=np.flatnonzero(~np.isin(loc,sites));outside=x[keep]
    if scope=='pinned':
        # Dense shell and poles are already represented in the first table.
        j2=(outside[:,J].astype('i4')**2).sum(1)
        drop=(j2==96)&~outside[:,24:].any(1)
        hide=(outside[:,:24]==0).all(1)
        outside=outside[~(drop|hide)]
    Y,kind=np.unique(outside[:,K],axis=0,return_inverse=True)
    T=np.ascontiguousarray(outside[:,J].astype('f').T);maxs=np.full((len(sites),len(Y)),-192,dtype='i2')
    g=W[sites].astype('f')@T
    for i,q in enumerate(g.astype('i2')):np.maximum.at(maxs[i],kind,q)
    return np.r_[S,Y]/np.sqrt(128.),np.c_[HM[sites],maxs]/(8*np.sqrt(128.)),keep


def native_seed(site,nn,rng):
    V=NATIVE[NS==site][:,K].astype('f8')/8
    return unit(np.r_[V[:nn],rng.standard_normal((max(nn-len(V),0),11))])


def solve(w):
    job,classes,sites,counts,paired,seed=w
    rng=np.random.default_rng(seed);a=A
    nums=np.array(counts,dtype='i4')//(2 if paired else 1);p=np.repeat(np.arange(len(sites)),nums)
    n=len(p);i,j=np.triu_indices(n,1);u,v=p[i],p[j]
    Q=G[np.ix_(sites,sites)].astype('f8')/64;c=Q[u,v]
    C,F,keep=exterior(sites,a.exterior)
    F=np.ascontiguousarray(F[p]);ofs=0;x=[]
    for k,r in enumerate(sites):
        if a.native_start and not paired:
            V=native_seed(r,nums[k],rng)
        else:
            U=WB[r//32].astype('f8')/8;R=TEMPLATE[(int(r)+seed)%32]@U
            V=R if paired else np.r_[R,-R]
            V=V[rng.permutation(len(V))[:nums[k]]]
            if len(V)<nums[k]:V=np.r_[V,unit(rng.standard_normal((nums[k]-len(V),11)))]
        x.append(V)
    X0=unit(np.concatenate(x)+a.noise*rng.standard_normal((n,11)))
    alpha_group=np.arange(n) if a.vary_rows else p
    alpha_count=n if a.vary_rows else len(sites)
    p0=np.full(alpha_count,np.sqrt(a.start/2))
    if a.unequal:p0+=rng.uniform(-.02,.024,len(p0))
    # Standard direct-body seeds need to move to open actual stock, not just
    # maintain the contract-template residual angle.
    Gidx=None;Gnorm=C
    BOUNDS=[(None,None)]*(n*11)+[(np.sqrt(a.low/2),np.sqrt(a.high/2))]*alpha_count
    if not a.unequal:BOUNDS=[(None,None)]*(n*11)+[(np.sqrt(a.start/2),np.sqrt(a.start/2))]*alpha_count
    v0=np.r_[X0.ravel(),p0];best=2.;history=[]

    def compose(flat):
        z=flat[:n*11].reshape(-1,11);R=np.linalg.norm(z,axis=1);z=z/R[:,None]
        al=flat[n*11:];ve=al[alpha_group];be=np.sqrt(1-ve*ve)
        return z,R,ve,be

    def eval_now(flat,full=False):
        z,R,ve,be=compose(flat);m=(z@z.T)[i,j]
        peer=(abs(m) if paired else m)*be[i]*be[j]+c*ve[i]*ve[j]
        g=z@C.T;ex=(abs(g) if paired else g)*be[:,None]+F*ve[:,None]
        return peer,ex

    def fit(flat,margin,scale,shift,edges,guards):
        z,R,ve,be=compose(flat)
        l,q=edges;cf=Q[p[l],p[q]]
        m=(z@z.T)[l,q]
        sg=np.sign(m) if paired else np.ones(len(m));am=m*sg
        val=am*be[l]*be[q]+cf*ve[l]*ve[q]-.5+margin
        x=np.maximum(val,0);pow=(x*scale)**4;f=np.dot(x*x,1+pow);y=2*x*(1+3*pow)
        H=np.zeros((n,n));H[l,q]=y*be[l]*be[q]*sg;H+=H.T;D=H@z
        dal=np.bincount(l,weights=y*(cf*ve[q]-(ve[l]/be[l])*be[q]*am),minlength=n)
        dal+=np.bincount(q,weights=y*(cf*ve[l]-(ve[q]/be[q])*be[l]*am),minlength=n)
        if guards is None:
            g=z@C.T;t=np.sign(g) if paired else np.ones(g.shape);ag=g*t
            x=np.maximum(0,ag*be[:,None]+F*ve[:,None]-.5+margin);pow=(x*scale)**4
            f+=np.sum(x*x*(1+pow));y=2*x*(1+3*pow)
            D+=(y*t*be[:,None])@C
            dal+=(y*(F-ag*(ve/be)[:,None])).sum(1)
        else:
            ii,jj=guards;CG=Gnorm[jj];g=np.einsum('ij,ij->i',z[ii],CG);sg=np.sign(g) if paired else np.ones(len(g));g*=sg
            x=np.maximum(0,g*be[ii]+F[ii,jj]*ve[ii]-.5+margin);pow=(x*scale)**4
            f+=np.dot(x*x,1+pow);yy=2*x*(1+3*pow)
            for h in range(11):D[:,h]+=np.bincount(ii,weights=yy*be[ii]*sg*CG[:,h],minlength=n)
            dal+=np.bincount(ii,weights=yy*(F[ii,jj]-g*ve[ii]/be[ii]),minlength=n)
        if shift:
            dd=z-X0;f+=shift*(dd*dd).sum();D+=2*shift*dd
        dd=(D-(D*z).sum(1)[:,None]*z)/R[:,None]
        return f,np.r_[dd.ravel(),np.bincount(alpha_group,weights=dal,minlength=alpha_count)]

    if a.warm:
        f=Path(a.warm);m=np.load(f)
        if bool(m['paired'])==paired:
            lut={s:n0 for n0,s in enumerate(m['sites'])};y=m['residual'];g=m['groups']
            for h,s in enumerate(sites):
                k=lut.get(s)
                if k is None:continue
                x=np.flatnonzero(p==h);u=y[g==k];n0=min(len(x),len(u))
                v0[:n*11].reshape(-1,11)[x[:n0]]=u[:n0]
                level=m['alpha'];hp=level[k] if len(level)==len(m['sites']) else level[np.flatnonzero(g==k)[:n0]]
                if a.vary_rows:v0[n*11+x[:n0]]=hp
                else:v0[n*11+h]=np.mean(hp)
    for turn in range(a.rounds):
        pv,ex=eval_now(v0);old=max(pv.max(initial=-1.),ex.max(initial=-1.))
        # Reselect literal paid constraints after each optimizer block.
        cut=.365 if turn==0 else .455 if turn==1 else .473
        q=(pv>cut)|a.all_pairs;edges=(i[q],j[q]);use=ex>max(cut,.375)
        guards=np.where(use) if F.size>900000 and np.count_nonzero(use)<F.size*.20 else None
        margin=(2e-6 if a.margin==0 else a.margin)
        opt=minimize(fit,v0,args=(margin,[12.,36.,85.,145.][min(turn,3)],1e-7 if turn<2 else 1e-9,edges,guards),
                     jac=True,method='L-BFGS-B',bounds=BOUNDS,options=dict(maxiter=a.iters,gtol=4e-10,ftol=3e-16,maxcor=14))
        v0=opt.x;pv,ex=eval_now(v0);val=max(pv.max(initial=-1.),ex.max(initial=-1.))
        z,r,ve,be=compose(v0)
        history.append(dict(maxdot=float(val),peer=float(pv.max(initial=-1.)),guard=float(ex.max(initial=-1.)),
                            pair_over=int((pv>.5).sum()),guard_over=int((ex>.5).sum()),nit=int(opt.nit)))
        if val<best:
            best=val
            xyz=np.zeros((n,27));xyz[:,J]=W[sites[p]]*(ve/8)[:,None];xyz[:,K]=z*be[:,None]
            if paired:
                counterpart=xyz.copy();counterpart[:,K]*=-1;xyz=np.r_[xyz,counterpart]
            np.savez_compressed(a.output/f'fit{job}.npz',xyz=xyz,sites=sites,groups=p,counts=counts,scope=a.exterior,
                                keep=keep,peak=best,paired=paired,residual=z,alpha=v0[n*11:])
        if best<.5-2e-8: break
    return dict(job=job,classes=classes,sites=len(sites),points=int(sum(counts)),paired=paired,
                maximum=float(best),history=history)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock',type=Path);p.add_argument('template',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--classes',type=int,nargs='+',default=[0,65]);p.add_argument('--width',type=int,default=32)
    p.add_argument('--counts',type=int,nargs='+',default=[24]);p.add_argument('--trials',type=int,default=6)
    p.add_argument('--workers',type=int,default=6);p.add_argument('--iters',type=int,default=600);p.add_argument('--rounds',type=int,default=4)
    p.add_argument('--start',type=float,default=.75);p.add_argument('--low',type=float,default=.64);p.add_argument('--high',type=float,default=.96)
    p.add_argument('--unequal',action='store_true');p.add_argument('--margin',type=float,default=.00006)
    p.add_argument('--noise',type=float,default=.025);p.add_argument('--seed',type=int,default=809)
    p.add_argument('--paired',action='store_true');p.add_argument('--native-start',action='store_true');p.add_argument('--warm',type=Path)
    p.add_argument('--all-pairs',action='store_true')
    p.add_argument('--vary-rows',action='store_true')
    p.add_argument('--exterior',choices=['relaxed','clean','pinned'],default='relaxed')
    a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True);initialize(a)
    rng=np.random.default_rng(a.seed);work=[]
    if len(a.counts)==1:a.counts*=len(a.classes)
    assert len(a.counts)==len(a.classes)
    assert not a.paired or all(n%2==0 for n in a.counts)
    for k in range(a.trials):
        sites=np.concatenate([32*c+(np.arange(32) if a.width==32 else np.sort(rng.choice(32,a.width,replace=False))) for c in a.classes])
        work.append((k,a.classes,sites,np.repeat(a.counts,a.width),a.paired,a.seed+k*121))
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for r in pool.map(solve,work):print(json.dumps(r),flush=True)


if __name__=='__main__':main()
