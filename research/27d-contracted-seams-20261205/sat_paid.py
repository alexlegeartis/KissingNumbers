"""Solve paid native-peripheral banks with exact precomputed conflicts."""
import argparse
import json
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('bank',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--workers',type=int,default=10);p.add_argument('--seconds',type=float,default=120)
    p.add_argument('--maximize',action='store_true');p.add_argument('--force-new',action='store_true')
    p.add_argument('--require-kind',type=int);p.add_argument('--require-count',type=int,default=1);a=p.parse_args()
    z=np.load(a.bank);old=z['old'];N=len(z['a']);F=len(z['fixed']);target=210109-F
    M=cp_model.CpModel();v=[M.NewBoolVar('') for _ in range(N)]
    # One implication per vertex compresses dense local point conflicts.
    ii,jj=z['i'],z['j'];off=np.r_[0,np.cumsum(np.bincount(ii,minlength=N))]
    assert np.all(ii[1:]>=ii[:-1])
    for i in np.flatnonzero(np.diff(off)):
        M.AddBoolAnd([v[int(j)].Not() for j in jj[off[i]:off[i+1]]]).OnlyEnforceIf(v[i])
    if 'J' in z.files:
        A,B,J=z['a'],z['b'],z['J'];n0=((A[:,J].astype('i4')**2).sum(1)==64)&~B[:,J].any(1)
        u=np.flatnonzero(n0);_,k=np.unique(A[u][:,J],axis=0,return_inverse=True);k=k.ravel()
        for i in range(k.max(initial=-1)+1):
            h=u[k==i]
            if len(h)>22:M.Add(sum(v[j] for j in h)<=22)
        t=A[:,24:];I=np.flatnonzero(((t.astype('i4')**2).sum(1)==64)&~B[:,24:].any(1))
        for tt in np.unique(t[I],axis=0):
            h=I[np.all(t[I]==tt,axis=1)]
            if len(h)>48:M.Add(sum(v[j] for j in h)<=48)
    if a.force_new:
        M.AddBoolOr([v[i] for i in np.setdiff1d(np.arange(N),old)])
    if a.require_kind is not None:
        which=np.flatnonzero(z['kind']==a.require_kind);M.Add(sum(v[j] for j in which)>=a.require_count)
    if a.maximize:M.Maximize(sum(v));M.Add(sum(v)>=len(old))
    else:M.Add(sum(v)>=target)
    o=set(old.tolist())
    for i,u in enumerate(v):M.AddHint(u,int(i in o))
    S=cp_model.CpSolver();S.parameters.max_time_in_seconds=a.seconds;S.parameters.num_search_workers=a.workers
    r=S.Solve(M)
    if r in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        Q=np.flatnonzero([S.BooleanValue(x) for x in v]);np.savez_compressed(a.output,a=z['a'][Q],b=z['b'][Q],keep=z['fixed'],selected=Q)
        count=F+len(Q)
    else:count=None
    print(json.dumps(dict(status=S.StatusName(r),count=count,objective_bound=F+S.BestObjectiveBound() if a.maximize else None)),flush=True)


if __name__=='__main__':main()
