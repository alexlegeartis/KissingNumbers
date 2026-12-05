"""Carry a spare-axis insertion into the actual neighbouring projection fibres."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path
import sys
import numpy as np
from numba import njit
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'26-27-shell-transplants-20261205'))
from ambient import scan,unit


@njit(cache=True)
def objective(flat,reference,weights,W,I,J,L,M,margin,scale):
    n,d=reference.shape
    F=flat.reshape(n,d);V=F.copy();N=np.empty(n);G=np.zeros_like(V);value=0.
    for i in range(n):
        N[i]=1./np.sqrt(np.dot(F[i],F[i]));V[i]*=N[i]
        for j in range(d):
            u=V[i,j]-reference[i,j];value+=weights[i]*u*u
            G[i,j]=2*weights[i]*u
    for k in range(len(I)):
        i,j=I[k],J[k];v=np.dot(V[i],W[j])-.5+margin
        if v>0:
            t=(scale*v)**4;value+=v*v*(1+t);w=2*v*(1+3*t)
            for h in range(d):G[i,h]+=w*W[j,h]
    for k in range(len(L)):
        i,j=L[k],M[k];v=np.dot(V[i],V[j])-.5+margin
        if v>0:
            t=(scale*v)**4;value+=v*v*(1+t);w=2*v*(1+3*t)
            for h in range(d):G[i,h]+=w*V[j,h];G[j,h]+=w*V[i,h]
    for i in range(n):
        t=np.dot(G[i],V[i]);G[i]=(G[i]-t*V[i])*N[i]
    return value,G.ravel()


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel().tolist()


def job(work):
    k,v,pay=work;a=ARGS;rng=np.random.default_rng(a.seed+k*3341);F=X;native=SITE
    v=unit(v.astype('f8')[None,:])[0];r=F[pay]
    slots=np.asarray([LOOK.get(m,-1) for m in key(RAW[pay][:,JIDX]) if m in LOOK]);slots=slots[slots>=0].astype('i4')
    # Three modes separate a pure head fit, an exact four-owner fibre wave,
    # and a wider two-sided reflected neighbourhood.
    root=np.array(sorted(set(pay.tolist())),dtype='i4')
    if k%3:
        ids=np.flatnonzero(np.isin(native,slots));root=np.union1d(root,ids).astype('i4')
    if k%3==2:
        head=np.flatnonzero(HEAD & np.all(RAW[:,JIDX]==(-RAW[pay[0],JIDX]),axis=1));root=np.union1d(root,head).astype('i4')
    keep=np.ones(len(F),bool);keep[root]=False
    x0=F[root].copy();core=np.isin(root,pay);quiet=x0.copy()
    if k%4==0:
        z=quiet[core]@v;t=quiet[core]-z[:,None]*v;quiet[core]=.53*v+np.sqrt(1-.53**2)*unit(t)
    if k%4==1:
        # Bias the freed cap's body directions toward their own fibre rather
        # than forcing all rows to share the old head's tail latitude.
        t=quiet[core];T=t.copy();T[:,24:]*=.62
        if len(t):
            H=rng.standard_normal((len(t),len(KIDX)-3));H/=np.linalg.norm(H,axis=1,keepdims=True)
            T[:,KIDX[:-3]]+=.16*H;quiet[core]=unit(T)
    W=np.r_[v[None,:],quiet];best=2.;hist=[];anc=pay.copy()
    for it in range(a.rounds):
        FX=np.flatnonzero(keep);ext=F[FX];i,j,_=scan(W,ext,max(.466,.482-.001*it))
        jj,j=np.unique(j,return_inverse=True)
        l,m=np.triu_indices(len(W),1);take=(W@W.T)[l,m]>.398 if it==0 else (W@W.T)[l,m]>.456
        ref=np.r_[v[None,:],F[root]];main=np.isin(root,anc)
        soft=np.r_[.000001,np.where(main,5e-7 if it>=2 else 1e-5,1.8e-4 if it<5 else 3e-5)]
        # Actual source guards away from the head opening retain a trust cage.
        width=np.r_[.24,np.where(main,.25,a.cage if it<5 else a.cage*1.35)]
        bounds=list(zip((ref-width[:,None]).ravel(),(ref+width[:,None]).ravel()))
        out=minimize(objective,W.ravel(),args=(ref,soft,ext[jj],i,j,l[take],m[take],2e-6,[18.,28.,40.,55.,70.][min(4,it)]),
                     jac=True,method='L-BFGS-B',bounds=bounds,options={'maxiter':a.iters,'gtol':3e-9,'ftol':3e-16,'maxcor':16})
        W=unit(out.x.reshape(-1,27));u,s,rd=scan(W,ext,.49995)
        pi=(W@W.T)[l,m];worst=max(pi.max(initial=-1.),rd.max(initial=-1.))
        if worst<best:
            best=worst
            np.savez_compressed(a.output/f'fit{k:03}.npz',xyz=W,keep=FX,release=root,scope='pinned',source=LABEL,
                                start=v,seed_head=pay,worst=worst)
        hist.append(dict(round=it,variables=len(W),actual_guard_count=len(i),peer_over=int((pi>.5).sum()),outside_over=int((rd>.5).sum()),peak=float(worst)))
        if worst<.5-2e-8:break
        mask=rd>.50000005
        if not mask.any():continue
        j,iv=np.unique(s[mask],return_inverse=True);loss=np.bincount(iv,weights=(rd[mask]-.5)**1.44)
        extra=FX[j[np.argsort(loss)[-a.breadth:]]]
        if k%3 and it%2==0:
            newsite=native[extra];s0=newsite[newsite>=0][:max(1,a.breadth//8)]
            if len(s0):extra=np.union1d(extra,np.flatnonzero(keep&np.isin(native,s0)))
        extra=extra[:max(0,a.max_rows-len(root))]
        keep[extra]=False;root=np.r_[root,extra];W=np.r_[W,F[extra]]
    return dict(job=k,initial=len(core)+1,root_sites=len(np.unique(slots)),best=float(best),history=hist)


def main():
    global X,RAW,JIDX,KIDX,SITE,LOOK,ARGS,LABEL,HEAD
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('spare',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--alternate',type=Path);p.add_argument('--trials',type=int,default=36);p.add_argument('--workers',type=int,default=18)
    p.add_argument('--rounds',type=int,default=15);p.add_argument('--breadth',type=int,default=12);p.add_argument('--max-rows',type=int,default=280)
    p.add_argument('--iters',type=int,default=350);p.add_argument('--seed',type=int,default=84245);p.add_argument('--cage',type=float,default=.041)
    ARGS=p.parse_args();a=ARGS;a.output.mkdir(exist_ok=True,parents=True)
    z=np.load(a.stock);D=np.load(a.spare)['candidate'];JIDX,KIDX=z['J'],z['K'];base=z['base'];labels=z['old_site']
    RAW=np.load(a.alternate)['coordinates'] if a.alternate else base
    LABEL='alternate96' if a.alternate else 'incumbent';X=RAW.astype('f8')/np.sqrt(128.)
    LOOK=dict(zip(key(z['projection']),range(len(z['projection']))));src=dict(zip(key(base),labels))
    SITE=np.array([src.get(w,-1) for w in key(RAW)],dtype='i4');HEAD=(RAW[:,24:].astype('i4')**2).sum(1)==64
    H=np.flatnonzero(HEAD);M=D.astype('f')@RAW[H].astype('f').T;price=(M>64).sum(1);f=np.flatnonzero((price>=2)&(price<=4));rng=np.random.default_rng(a.seed)
    plans=[];repeat=set();Y=RAW.astype('f')
    for i in rng.permutation(f):
        u=np.flatnonzero(Y@D[i].astype('f')>64)
        if not 2<=len(u)<=4 or not HEAD[u].all():continue
        q=tuple(u.tolist())
        if q in repeat:continue
        repeat.add(q);plans.append((len(plans),D[i],u))
        if len(plans)>=a.trials:break
    print(json.dumps(dict(jobs=len(plans),baseline=LABEL)),flush=True)
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as E:
        for ans in E.map(job,plans):print(json.dumps(ans),flush=True)


if __name__=='__main__':main()
