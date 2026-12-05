"""Pay actual exterior motion around attempted record-sized contracted patches."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'26-27-shell-transplants-20261205'))
from ambient import active,scan,unit


def opt(job):
    k,path=job;a=ARG
    w=np.load(path);Y=w['xyz'];old=w['keep'];assert str(w['scope'])=='pinned'
    keep=np.zeros(len(STOCK),bool);keep[old]=True;released=[];claim=len(Y)
    base=STOCK;guard=np.flatnonzero(keep);Q=base[guard];state=Y.copy();best=2.;history=[]
    for r in range(a.rounds):
        guard=np.flatnonzero(keep);Q=base[guard];p,q,d=scan(state,Q,.49996)
        select=d>.5000001
        if select.any():
            x,k0=np.unique(q[select],return_inverse=True);w0=np.bincount(k0,weights=np.maximum(3e-7,d[select]-.5)**1.5)
            j=guard[x[np.argsort(w0)[-a.expand:]]];released.extend(j);keep[j]=False
            state=np.r_[state,base[j]]
        guard=np.flatnonzero(keep);Q=base[guard]
        p,q,data=scan(state,Q,.478 if r<2 else .484)
        zz,q=np.unique(q,return_inverse=True)
        u,v=np.triu_indices(len(state),1);u,v=u[(state@state.T)[u,v]>.44],v[(state@state.T)[u,v]>.44]
        center=np.r_[Y,base[np.asarray(released,dtype='i4')]]
        radius=np.r_[np.full(claim,.19),np.full(len(released),a.clamp)]
        bounds=list(zip((center-radius[:,None]).ravel(),(center+radius[:,None]).ravel()))
        args=(center,p,q,0,u,v,Q[zz],2e-6,1e-6,-min(120.,25.+r*8.))
        f=minimize(active,np.ascontiguousarray(state.ravel()),args=args,jac=True,bounds=bounds,method='L-BFGS-B',
                   options=dict(maxiter=a.iters,gtol=4e-9,ftol=3e-16,maxcor=14))
        state=unit(f.x.reshape(-1,27));u,v=np.triu_indices(len(state),1)
        d=np.einsum('ij,ij->i',state[u],state[v]);p,q,e=scan(state,Q,.4999)
        got=max(d.max(initial=-1.),e.max(initial=-1.))
        history.append(dict(maxdot=float(got),peer=float(d.max(initial=-1.)),exterior=float(e.max(initial=-1.)),
                            pair_over=int((d>.5).sum()),outside_over=int((e>.5).sum()),free=len(state)))
        if got<best:
            best=got
            np.savez_compressed(a.output/f'ambient{k:02d}.npz',xyz=state,sites=np.load(path)['sites'],
                                keep=guard,scope='pinned',peak=got,source=str(path))
        if best<.5-2e-8:break
    return dict(job=k,source=str(path),best=float(best),history=history)


def main():
    global STOCK,ARG
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('output',type=Path)
    p.add_argument('inputs',type=Path,nargs='+');p.add_argument('--expand',type=int,default=10)
    p.add_argument('--workers',type=int,default=8);p.add_argument('--rounds',type=int,default=11)
    p.add_argument('--iters',type=int,default=320);p.add_argument('--clamp',type=float,default=.055)
    a=p.parse_args();ARG=a;STOCK=np.load(a.stock)['base']/np.sqrt(128.);a.output.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as E:
        for r in E.map(opt,enumerate(a.inputs)):print(json.dumps(r),flush=True)


if __name__=='__main__':main()
