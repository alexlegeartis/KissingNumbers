"""Look for positive trades by growing owner-release windows in a mixed donor pool."""
import argparse
from multiprocessing import get_context
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model
from closure import load
from fusion import graph

def attempt(seed):
    rng=np.random.default_rng(seed+args.seed)
    target=int(rng.choice([12,18,24,36,48,64]))
    j=rng.choice(starts)
    B=set(BL[j,:int(COST[j])])
    on=np.zeros(g.shape[1]+1,bool)
    horizon=np.zeros(len(y),bool)
    for t in range(40):
        on[list(B)]=True
        N=np.unique(np.concatenate([tr.indices[tr.indptr[i]:tr.indptr[i+1]] for i in B]))
        if len(N)>30000:
            break
        if len(N)>1500:
            s=rng.choice(N,1500,replace=False)
        else:
            s=N
        miss=(~on[BL[s]]).sum(1)-padding[s]
        # Pick an incoming support with several already-released owners.
        ready=(miss>0)&(len(B)+miss<=target)&(miss<COST[s])
        if not ready.any():
            break
        if t<15 or rng.random()>.3:
            quality=miss[ready]+rng.random(sum(ready))*2
        else:
            quality=rng.random(sum(ready))
        ii=s[ready][quality.argmin()]
        B.update(BL[ii,:int(COST[ii])])
        if len(B)>=target:
            break
    on[list(B)]=True
    on[-1]=True
    within=np.flatnonzero(on[BL].all(1))
    if len(within)<=len(B) or len(within)>2500:
        return 'skip',len(B),len(within),None
    G=graph(y[within],y[within],c[within],c[within])
    m=cp_model.CpModel()
    yd=[m.NewBoolVar('') for _ in within]
    owners=sorted(B)
    xd={j:m.NewBoolVar('') for j in owners}
    for i,k in enumerate(within):
        rr=G.indices[G.indptr[i]:G.indptr[i+1]]
        m.AddBoolAnd([yd[j].Not() for j in rr if j>i]).OnlyEnforceIf(yd[i])
        m.AddBoolAnd([xd[j] for j in BL[k,:int(COST[k])]]).OnlyEnforceIf(yd[i])
    m.Add(sum(yd)-sum(xd.values())>=1)
    for v in yd:m.AddHint(v,False)
    for v in xd.values():m.AddHint(v,False)
    s=cp_model.CpSolver()
    s.parameters.max_time_in_seconds=args.seconds
    s.parameters.num_search_workers=1
    s.parameters.random_seed=seed+11
    status=s.Solve(m)
    if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        j=within[np.flatnonzero([s.BooleanValue(v) for v in yd])]
        block=np.unique(g[j].indices)
        return s.StatusName(status),len(B),len(within),(j,block)
    return s.StatusName(status),len(B),len(within),None

def main():
    global args,x,y,c,g,BL,COST,padding,tr,starts
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('pool',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--trials',type=int,default=640);p.add_argument('--workers',type=int,default=12)
    p.add_argument('--seconds',type=float,default=1.5);p.add_argument('--seed',type=int,default=11775)
    args=p.parse_args()
    x,y,c,m,g=load(args)
    COST=np.diff(g.indptr);tr=g.T.tocsr()
    w=int(COST.max());BL=np.full((len(y),w),g.shape[1],dtype='i4')
    padding=w-COST
    for i,n in enumerate(COST):
        BL[i,:n]=g.indices[g.indptr[i]:g.indptr[i+1]]
    starts=np.flatnonzero((COST<=8)&~c)
    print('start',len(y),len(starts),flush=True)
    from collections import Counter
    seen=Counter()
    with get_context('fork').Pool(args.workers) as pool:
        for i,(tag,n,k,win) in enumerate(pool.imap_unordered(attempt,range(args.trials),chunksize=1)):
            seen[tag]+=1
            if i%50==0:
                print(i,tag,n,k,dict(seen),flush=True)
            if win is not None:
                rows,omit=win
                keep=np.ones(len(x),bool);keep[omit]=False
                pack=np.r_[x[keep],y[rows]]
                np.savez_compressed(args.output,points=pack,removed=omit,added=y[rows])
                print('gain',len(pack)-len(x),n,k,dict(seen),flush=True)
                pool.terminate()
                return
    print('complete',args.trials,dict(seen),flush=True)
if __name__=='__main__':main()
