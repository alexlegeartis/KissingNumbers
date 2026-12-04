"""Soft-constraint 477-point 27D sections for full ambient refinement."""
import argparse
from itertools import permutations
from pathlib import Path
import numpy as np
from numba import njit
from scipy.optimize import minimize

K = np.r_[0, 2, 4, 5, 6, 10, 11, 23, 24, 25, 26]
J = np.setdiff1d(np.arange(27), K)


def unit(x):
    return x / np.linalg.norm(x, axis=1, keepdims=True)


@njit(cache=True)
def anneal(penalty, selfcost, ref, iterations, temperature, seed):
    np.random.seed(seed)
    sel=ref.copy()
    occupied=np.zeros(len(selfcost),dtype=np.bool_)
    local=selfcost.copy()
    for x in sel:
        occupied[x]=True
        local+=penalty[x]
    total=0.
    for i,x in enumerate(sel):
        total+=selfcost[x]
        for y in sel[:i]:
            total+=penalty[x,y]
    best=total;win=sel.copy()
    for i in range(iterations):
        src=np.random.randint(len(sel))
        dst=np.random.randint(len(local))
        if occupied[dst]:
            continue
        a=sel[src]; b=dst
        chang=local[b]-local[a]-penalty[a,b]
        t=temperature*(.003**((i%20000)/20000.))
        if chang<0 or np.random.random()<np.exp(-chang/t):
            sel[src]=b;occ=occupied;occ[a]=False;occ[b]=True
            total+=chang
            local+=penalty[b]-penalty[a]
            if total<best-1e-14:
                best=total
                win=sel.copy()
    return best,win


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input27',type=Path);p.add_argument('input26',type=Path)
    p.add_argument('witness26',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--seed',type=int,default=0);p.add_argument('--loops',type=int,default=6)
    p.add_argument('--archive',type=Path, default=Path('/tmp/kiss-rebuild-dec04'))
    a=p.parse_args()
    X=np.load(a.input27)['integer']
    interior=~np.any(X[:,J],axis=1)
    ext=np.unique(X[~interior][:,K],axis=0)/np.sqrt(128)
    old=X[interior][:,K]/np.sqrt(128)
    q=np.load(a.input26)['integer']
    stock=q[~np.any(q[:,J],axis=1)][:,K[:-1]]
    data=np.load(a.witness26)
    F=unit(np.r_[stock,data['integer_rays'][:105,K[:-1]]])
    rng=np.random.default_rng(576+a.seed)
    variants=[]
    for j in rng.choice(6,3,replace=False):
        S=list(permutations(range(3)))[j]
        for sg in (-1,1):
            for amp in (0.,.025,-.025):
                y=np.zeros((len(F),len(K)))
                y[:,:8]=F[:,:8]*np.sqrt(1-amp**2)
                y[:,8+S[0]]=F[:,8]*np.sqrt(1-amp**2)
                y[:,8+S[1]]=sg*F[:,9]*np.sqrt(1-amp**2)
                y[:,8+S[2]]=amp
                variants.append(y)
    if a.archive.exists():
        for label in ('01','02','12'):
            ap=a.archive/f'data27_{label}.npz'
            if not ap.is_file():continue
            R=np.load(ap)['frame'].astype(float);R=unit(R)
            charts=[]
            for folder in (f'p27_{label}',f'replay_27_{label}',f'h2_{label}'):
                for src in (a.archive/folder).glob('*.txt'):
                    population=src.read_text().splitlines()
                    selected=rng.choice(len(population),min(160,len(population)),replace=False)
                    for i in selected:
                        q=list(map(int,population[i].split()))
                        if len(q)>=11:
                            charts.append(q[:11])
            if charts:
                P=np.array(charts,dtype=float)
                P=P[np.any(P,axis=1)]
                for scale in [1.,np.sqrt(2)]:
                    Q=P.copy();Q[:,27-int(label[0])-int(label[1])-16]*=scale
                    variants.append(unit(Q) @ R)
    y0=np.concatenate(variants)
    y0=y0[np.all(np.isfinite(y0),axis=1)]
    y1=np.r_[old,y0]
    _,i=np.unique(np.rint(y1*1e7).astype('i8'),axis=0,return_index=True)
    y=y1[np.sort(i)]
    kept=np.ones(len(y),bool);xmax=np.zeros(len(y));pen0=np.zeros(len(y))
    for j in range(0,len(y),96):
        sl=slice(j,j+96)
        z=y[sl]@ext.T; xmax[sl]=z.max(1)
        pen0[sl]=np.maximum(z-.500000001,0).max(1)**2
        kept[sl]=xmax[sl]<.585
    y=y[kept];pen0=pen0[kept]
    if len(y)>7500:
        q=np.argsort(pen0+rng.random(len(y))*.004)
        take=np.r_[np.arange(len(old)),q[q>=len(old)][:7500-len(old)]]
        pen0=pen0[take];y=y[take]
    e=np.empty((len(y),len(y)),dtype='f')
    for j in range(0,len(y),256):
        sl=slice(j,j+256)
        e[sl]=(np.maximum(y[sl]@y.T-.500000001,0)**2).astype('f')
    e[np.diag_indices_from(e)]=0
    print('candidates',len(y),flush=True)
    best=10.;
    for run in range(a.loops):
        p0=pen0*(.4,.85,1.3,1.7)[run%4]
        ref=np.r_[np.arange(len(old)),int(np.argmin(e[len(old):,:len(old)].sum(1)+p0[len(old):])+len(old))]
        z,s=anneal(e,p0,ref,180000,.0002+(.0001*(run%4)),a.seed*200+run)
        changed=(s>=len(old)).sum()
        YY=y[s].copy();peak=np.max((YY@YY.T)[np.triu_indices(len(YY),1)])
        rank=z
        print(run,float(rank),'imported',int(changed),'peer',float(peak),flush=True)
        if rank<best:
            best=rank;new=np.zeros((len(s),27));new[:,K]=YY
            np.savez_compressed(a.output,new=new,drop=np.flatnonzero(interior))

if __name__=='__main__':
    main()
