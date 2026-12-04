"""Generate enlarged 27D sections by jointly reselecting transplanted 26D rows."""
import argparse
from itertools import permutations, product
import json
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

K = np.r_[0, 2, 4, 5, 6, 10, 11, 23, 24, 25, 26]
J = np.setdiff1d(np.arange(27), K)


def unit(x):
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input27',type=Path)
    p.add_argument('input26',type=Path)
    p.add_argument('witness26',type=Path)
    p.add_argument('folder',type=Path)
    p.add_argument('--seed',type=int,default=0)
    p.add_argument('--trials',type=int,default=16)
    p.add_argument('--seconds',type=int,default=8)
    a=p.parse_args()
    X=np.load(a.input27)['integer']
    interior=~np.any(X[:,J],axis=1)
    ext=np.unique(X[~interior][:,K],axis=0)/np.sqrt(128)
    old=X[interior][:,K]/np.sqrt(128)
    k26=K[:-1]
    h=np.load(a.input26)['integer']
    s=h[~np.any(h[:,J],axis=1)][:,k26]
    rays=np.load(a.witness26)['integer_rays'][:105,k26]
    F=unit(np.r_[s,rays])
    rng=np.random.default_rng(a.seed+1971)
    a.folder.mkdir(exist_ok=True,parents=True)
    for t in range(a.trials):
        offsets=(t%4)*.008
        variants=[]
        tail_perm=list(permutations(range(3)))
        extras=(0,.02,-.02,.06,-.06) if t%2 else (0,.025,-.025)
        ex=.5+(.071 if t<4 else .06 if t<8 else .045)+offsets
        samp=rng.choice(len(tail_perm),size=3,replace=False) if t%3==2 else [rng.integers(len(tail_perm))]
        for j in samp:
            S=tail_perm[j]
            for sign in ([1,-1] if t%3==1 else [1]):
                for tail in extras:
                    f=np.zeros((len(F),len(K)))
                    f[:,:8]=F[:,:8]*np.sqrt(1-tail**2)
                    f[:,8+S[0]]=F[:,8]*np.sqrt(1-tail**2)
                    f[:,8+S[1]]=sign*F[:,9]*np.sqrt(1-tail**2)
                    f[:,8+S[2]]=tail
                    e=f@ext.T
                    v=np.max(e,axis=1)
                    f=f[v<ex]
                    variants.append(f)
        y=np.concatenate([old]+variants)
        _,ix=np.unique(np.rint(y*1e8).astype('i8'),axis=0,return_index=True)
        y=y[np.sort(ix)]
        v=y@ext.T
        extpeak=v.max(1)
        extmiss=np.count_nonzero(v>.5000001,axis=1)
        if len(y)<=477:continue
        model=cp_model.CpModel()
        take=[model.NewBoolVar('') for _ in y]
        model.Add(sum(take)==477)
        threshold=.5+(.032 if t%5==4 else .015 if t%5==3 else .008)
        prod=y@y.T
        conflict=np.triu(prod>threshold,1)
        for i,b in enumerate(conflict):
            j=np.flatnonzero(b)
            if len(j):
                model.AddBoolAnd([take[kk].Not() for kk in j]).OnlyEnforceIf(take[i])
        wt=np.rint(np.maximum(extpeak-.5,0)*28000)+np.sqrt(extmiss)*80
        if t%4==0:
            wt+=np.arange(len(y))>=len(old)
        wt+=rng.integers(0,40 if t%2 else 110,len(y))
        model.Minimize(sum(x*int(w) for x,w in zip(take,wt)))
        solver=cp_model.CpSolver()
        solver.parameters.num_search_workers=1
        solver.parameters.max_time_in_seconds=a.seconds
        solver.parameters.random_seed=a.seed*100+t+1
        result=solver.Solve(model)
        rec=dict(test=t,available=len(y),state=solver.StatusName(result),section_limit=threshold,
                 exterior_limit=ex,planes=samp.tolist() if hasattr(samp,'tolist') else [int(k) for k in samp])
        if result in (cp_model.OPTIMAL,cp_model.FEASIBLE):
            z=np.flatnonzero([solver.BooleanValue(u) for u in take])
            new=np.zeros((len(z),27));new[:,K]=y[z]
            rec.update(imported=int(np.count_nonzero(z>=len(old))),ext_peak=float(extpeak[z].max()))
            np.savez_compressed(a.folder/f'{t:02d}.npz',new=new,drop=np.flatnonzero(interior))
        print(json.dumps(rec),flush=True)

if __name__=='__main__':
    main()
