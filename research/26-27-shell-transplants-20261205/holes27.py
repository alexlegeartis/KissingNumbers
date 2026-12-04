"""Find new ambient holes without requiring any original body carrier."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--seed',type=int,default=3);p.add_argument('--attempts',type=int,default=32)
    a=p.parse_args()
    X=np.load(a.input)
    d=X['integer'].shape[1]
    z=np.r_[X['integer'],X['frac']/X['den'][:,None]]/np.sqrt(128)
    bb=np.ascontiguousarray(z.astype('f').T)
    bank=X['bank']/np.sqrt(128)
    rng=np.random.default_rng(81473+a.seed)
    best=1.
    final=[]
    for run in range(a.attempts):
        if run%5==1:
            y=bank[rng.integers(len(bank))].copy()
        elif run%5 in (2,3) and final:
            y=final[rng.integers(len(final))][1].copy()
            y+=rng.normal(0,.045 if run%5==2 else .12,d)
        else:
            y=rng.normal(size=d)
            y[24:]*=rng.uniform(1.3,3.8)
        y/=np.linalg.norm(y)
        baseline=1.
        for it in range(34):
            vals=y.astype('f')@bb
            thresh=max(.40,float(vals.max())-.05)
            # Few thousand explicit local caps, followed by full rescans.
            j=np.flatnonzero(vals>=thresh)
            sub=z[j]
            curr=sub@y
            floor=curr.max()
            grad=sub-curr[:,None]*y
            radius=.045 if it<7 else .015 if it<16 else .0035 if it<25 else .0007
            c=np.r_[np.zeros(d),1.]
            m=linprog(c,A_ub=np.c_[grad,-np.ones(len(j))],b_ub=-curr,
                      bounds=[(-radius,radius)]*d+[(None,None)],method='highs',
                      options={'threads':1,'primal_feasibility_tolerance':1e-8})
            if not m.success:break
            new=y+m.x[:-1]; new/=np.linalg.norm(new)
            npeak=float(np.max(new.astype('f')@bb))
            if npeak>floor+1e-7:
                new=y+.2*m.x[:-1]; new/=np.linalg.norm(new)
                npeak=float(np.max(new.astype('f')@bb))
            if npeak<=floor+1e-8:
                y=new
            if abs(npeak-floor)<4e-7 and it>22:
                break
        peak=float(np.max(z@y))
        final.append((peak,y))
        if peak<best:
            B=np.flatnonzero(z@y>.5000001)
            best=peak
            print(json.dumps(dict(seed=a.seed,attempt=run,largest=peak,blockers=len(B))),flush=True)
        if run%3==0 or run==a.attempts-1:
            ordered=sorted(final,key=lambda v:v[0])
            np.savez_compressed(a.output,rows=np.stack([t[1] for t in ordered]),peaks=[t[0] for t in ordered])
        if peak<.5-2e-8:
            break

if __name__=='__main__':
    main()
