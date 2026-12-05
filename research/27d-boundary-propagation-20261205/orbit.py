"""Optimize a reverse carrier with 128 anchors tied by an exact Golay action."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path
import numpy as np
from scipy.optimize import linprog,minimize
import reverse


def rank_extend(v,b):
    z=int(v)
    while z:
        i=z.bit_length()-1
        if b[i]:z^=b[i]
        else:b[i]=z;return True
    return False


def build_section(rng,prior):
    order=rng.permutation(len(G));b=[0]*8;choice=[]
    for row in prior:
        assert rank_extend(row[DB['I']]@(1<<np.arange(8)),b)
    for i in order:
        if len(choice)+len(prior)==A.rank:break
        if rank_extend(GI[i],b):choice.append(i)
    assert len(choice)+len(prior)==A.rank
    M=G[choice];basis=np.r_[prior,np.c_[M,rng.integers(0,2,(len(choice),3),dtype='i2')]]
    return 1-2*((BITS@basis)%2)


def diagonal_bound(sg,w,I,K,target=None,pair=True):
    # A sign change has dot 1-2 times the weight of the changed coordinates.
    # Include the companion with the whole residual reversed as well.
    c=(1.-sg[:,I]@np.square(w))/2;d=(1.-sg[:,K])/2
    M=np.c_[np.r_[c[1:],c],np.r_[d[1:],1-d]] if pair else np.c_[c[1:],d[1:]]
    rows=len(M)
    if target is None:
        res=linprog(np.r_[np.zeros(20),-1.],A_ub=np.c_[-M,np.ones(rows)],b_ub=np.zeros(rows),
                    A_eq=np.r_[np.ones(20),0][None,:],b_eq=[1.],bounds=[(.12,.49)]+[(0,None)]*20,
                    method='highs',options={'threads':1})
        if not res.success:raise RuntimeError(res.message)
        return res.x[-1],res.x[:-1]
    eye=np.eye(20);zero=np.zeros((rows,20))
    res=linprog(np.r_[np.zeros(20),np.ones(20)],A_ub=np.c_[np.r_[-M,eye,-eye],np.r_[zero,-eye,-eye]],
                b_ub=np.r_[np.full(rows,-.251),target,-target],A_eq=np.r_[np.ones(20),np.zeros(20)][None,:],
                b_eq=[1.],bounds=[(.12,.49)]+[(0,None)]*39,method='highs',options={'threads':1})
    return res.x[:20] if res.success else target


def prepare(a):
    global A,DB,G,GI,BITS,R,INV,SEEDS,WARM
    A=a
    with np.load(a.source) as z:DB={k:z[k] for k in z.files}
    with np.load(a.stock) as z:X=z['shell']
    R,INV=reverse.init(a)
    i=0;Z=X[np.abs(X[:,i])==6];assert len(Z)==4096
    b=(Z<0).astype('i2');G=b^b[0];assert len(np.unique(G,axis=0))==4096
    # The sign group recovered from one exceptional-coordinate slice of the
    # pinned Leech stock fixes every absolute support and the floor as a set.
    ref=[0]*24;words=G@(1<<np.arange(24));code=set(words.tolist())
    basis=[]
    for word in words:
        if rank_extend(word,ref):basis.append(word)
    assert len(basis)==12 and all(all(v^int(w) in code for v in code) for w in basis)
    F=np.r_[DB['floor'],DB['bw']];key=lambda f: np.ascontiguousarray(f,dtype='i2').view('V54').ravel()
    u=np.sort(key(F))
    for w in basis:
        sg=1-2*((int(w)>>np.arange(27))&1)
        assert np.array_equal(np.sort(key(F*sg)),u)
    GI=G[:,DB['I']]@(1<<np.arange(8));assert len(np.unique(GI))==128
    BITS=(np.arange(1<<a.rank)[:,None]>>np.arange(a.rank))&1
    SEEDS={}
    for f in a.seeds.glob('*.npz'):
        z=np.load(f);x=int(z['rows'][0]);y=z['xyz'];r=len(y)//2
        if len(y)==46 and np.count_nonzero(DB['centre'][x])==8 and z['maxdot']<.5:
            SEEDS[x]=y[:r]
    assert SEEDS
    WARM=[]
    if a.warm_orbit:
        for f in sorted(a.warm_orbit.glob('*.npz')):
            z=np.load(f)
            if z['maxdot']>=.5:continue
            size=len(z['orbit']);rank=size.bit_length()-1
            if rank>a.rank:continue
            pri=(1-z['orbit'][1<<np.arange(rank)])/2
            xx=z['xyz'][:int(z['source_rows'])//2]
            WARM.append((int(z['anchor']),xx,pri.astype('i2')))
        assert WARM, 'No feasible input orbit'


def fit(k):
    a=A;r=a.count if a.singleton else a.count//2;rng=np.random.default_rng(a.seed+4589*k)
    center,frames,I,K=[DB[n] for n in ('centre','frames','I','K')]
    if WARM:site,start,prior=WARM[k%len(WARM)]
    else:site=list(SEEDS)[k%len(SEEDS)];start=SEEDS[site];prior=np.empty((0,27),'i2')
    if a.stabilizer:
        assert len(prior)==a.rank
        sg=1-2*((BITS@prior)%2)
        cand=np.flatnonzero(np.count_nonzero(center,axis=1)==4)
        poss=[int(i) for i in cand if len(np.unique(center[i]*sg[:,I],axis=0))*a.stabilizer==len(sg)]
        if not poss:return dict(job=k,available=0)
        site=int(rng.choice(poss))
    w=center[site].astype('f8')/8
    chosen=[]
    for j in range(a.sections):
        ss=build_section(rng,prior);v0,wt=diagonal_bound(ss,w,I,K,pair=not a.singleton);chosen.append((v0,j,ss,wt))
    _,_,sg,wet=max(chosen,key=lambda x:x[:2]);sgI=sg[:,I];sgK=np.ascontiguousarray(sg[:,K].astype('f8'));m=sgI@np.square(w)
    size=len(sg);assert len(np.unique(sgI,axis=0))==size
    distinct=len(np.unique(center[site]*sgI,axis=0))
    yy=reverse.unit(start[:,K])
    if r<=len(yy):yy=yy[:r];t0=np.linalg.norm(start[:r][:,I],axis=1)
    else:yy=np.r_[yy,reverse.unit(rng.standard_normal((r-len(yy),19)))];t0=np.full(r,np.sqrt(.68/2))
    if k%4==0 and not WARM:yy=reverse.seed_frame(frames[site]/8,r,a.seed+k);t0=np.full(r,np.sqrt(.66/2))
    if a.stabilizer:yy=reverse.seed_frame(frames[site]/8,r,a.seed+k);t0=np.full(r,np.sqrt(.66/2))
    if a.singleton:
        e=(r+1)//2;yy=np.r_[yy[:e],-yy[:r-e]];t0=np.r_[t0[:e],t0[:r-e]]
    if a.sections>1:
        for i in range(r):
            target=np.r_[t0[i]**2,(1-t0[i]**2)*yy[i]**2]
            x=diagonal_bound(sg,w,I,K,target,pair=not a.singleton)
            yy[i]=np.where(yy[i]>=0,1,-1)*np.sqrt(x[1:]/(1-x[0]));t0[i]=np.sqrt(x[0])
    v=np.r_[reverse.unit(yy+rng.normal(0,.021,yy.shape)).ravel(),t0]
    bounds=[(None,None)]*(r*19)+[(.30,.699)]*r
    p=np.full(len(R),-2.);np.maximum.at(p,INV,reverse.PROJ_H@w)
    U=np.ones((size,r,r),bool);U[0]=np.triu(np.ones((r,r),bool),1)
    # Every pair can be translated to a comparison between one representative
    # and one signed group image. The three tail characters are free.
    H=np.zeros(len(R),bool);best=2.;history=[]
    ag=np.zeros_like(U)

    def values(x):
        y=x[:r*19].reshape(r,19);ns=np.linalg.norm(y,axis=1);y=y/ns[:,None]
        h=x[r*19:];return y,ns,h,np.sqrt(1-h*h)

    for n in range(a.rounds+1):
        y,_,h,l=values(v);d=y@((y[None,:,:]*sgK[:,None,:]).transpose(0,2,1))
        dv=m[:,None,None]*h[None,:,None]*h[None,None,:]+(d if a.singleton else abs(d))*l[None,:,None]*l[None,None,:]
        dx=h[:,None]*p+abs(y@R.T)*l[:,None]
        max1=float(dv[U].max());max2=float(dx.max());z=max(max1,max2)
        H|=(dx>.463).any(0);ag|=U&(dv>.446)
        history.append([z,max1,max2,int(ag.sum()),int(H.sum())])
        if z<best:
            best=z
            T=np.zeros((r,27));T[:,I]=h[:,None]*w;T[:,K]=l[:,None]*y
            W=T.copy();W[:,K]*=-1
            xyz=(T if a.singleton else np.r_[T,W])[None,:,:]*sg[:,None,:]
            np.savez_compressed(a.output/f'orbit{k}.npz',xyz=xyz.reshape(-1,27),orbit=sg,anchor=site,
                                source_rows=xyz.shape[1],singleton=a.singleton,keep_bw=a.keep_bw,maxdot=best)
        if z<.5-2e-8 or n==a.rounds:break
        gi,ii,jj=np.where(ag);g0=sgK[gi];m0=m[gi];rr=R[H];pp=p[H];r0=np.arange(len(gi))
        def fun(x):
            y,ns,h,l=values(x);li,lj=l[ii],l[jj];hi,hj=h[ii],h[jj]
            zi=y[ii];zj=y[jj];prod=np.einsum('ij,ij->i',zi*g0,zj);dp=prod if a.singleton else abs(prod)
            delta=np.maximum(0,m0*hi*hj+li*lj*dp-.499965);p0=(delta*62)**4
            val=np.dot(delta*delta,1+p0);der=2*delta*(1+3*p0)
            b=der*li*lj*(1 if a.singleton else np.sign(prod));s0=b[:,None]*g0
            gr=np.stack([np.bincount(ii,weights=s0[:,i]*zj[:,i],minlength=r)+np.bincount(jj,weights=s0[:,i]*zi[:,i],minlength=r) for i in range(19)],axis=1)
            gh=np.bincount(ii,weights=der*(m0*hj-dp*hi*lj/li),minlength=r)+np.bincount(jj,weights=der*(m0*hi-dp*hj*li/lj),minlength=r)
            d=y@rr.T;ad=abs(d);ex=np.maximum(0,h[:,None]*pp[None,:]+l[:,None]*ad-.499965);p1=(ex*62)**4
            val+=(ex*ex*(1+p1)).sum();u=2*ex*(1+3*p1)
            gr+=(u*l[:,None]*np.sign(d))@rr
            gh+=(u*(pp-(h/l)[:,None]*ad)).sum(1)
            gr=(gr-(gr*y).sum(1,keepdims=True)*y)/ns[:,None]
            return val,np.r_[gr.ravel(),gh]
        out=minimize(fun,v,jac=True,method='L-BFGS-B',bounds=bounds,options={'maxiter':a.iters,'gtol':3e-10,'ftol':1e-16,'maxcor':18});v=out.x
    reps=r if a.singleton else r*2
    return dict(job=k,site=site,orbit=size,distinct=distinct,count=reps,per_site=size*reps//distinct,
                diagonal=float(max(q[0] for q in chosen)),best=best,history=history)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('source',type=Path);p.add_argument('seeds',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--keep-bw',action='store_true');p.add_argument('--count',type=int,default=44);p.add_argument('--trials',type=int,default=12)
    p.add_argument('--workers',type=int,default=12);p.add_argument('--rounds',type=int,default=9);p.add_argument('--iters',type=int,default=650);p.add_argument('--seed',type=int,default=90331)
    p.add_argument('--sections',type=int,default=1);p.add_argument('--rank',type=int,default=7,choices=range(3,8));p.add_argument('--warm-orbit',type=Path)
    p.add_argument('--stabilizer',type=int,default=0,choices=(0,2,4,8));p.add_argument('--singleton',action='store_true')
    a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True);prepare(a)
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for q in pool.map(fit,range(a.trials)):print(json.dumps(q),flush=True)

if __name__=='__main__':main()
