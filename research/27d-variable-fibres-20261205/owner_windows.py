"""Try exchanges involving the new donors with exact mixed ray comparisons."""
import argparse
from multiprocessing import get_context
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.sparse import csr_matrix
from ortools.sat.python import cp_model

def attempt(seed):
    rng=np.random.default_rng(seed+args.seed)
    pivot=int(rng.choice(focus))
    target=int(rng.choice([9,14,20,28,40,52,64]))
    B=set(BL[pivot,:COST[pivot]])
    free=np.zeros(g.shape[1]+1,bool)
    for _ in range(30):
        free[list(B)]=True
        neighbors=np.unique(np.concatenate([tr.indices[tr.indptr[i]:tr.indptr[i+1]] for i in B]))
        if len(neighbors)>6000:
            s=rng.choice(neighbors,3000,replace=False)
        else:
            s=neighbors
        w=(~free[BL[s]]).sum(1)-padding[s]
        mask=(w>0)&(len(B)+w<=target)&(w<COST[s])
        if not mask.any():break
        ranks=w[mask]+rng.random(mask.sum())*2.7
        idx=int(s[mask][np.argmin(ranks)])
        B.update(BL[idx,:COST[idx]])
        if len(B)>=target:break
    free[list(B)]=True;free[-1]=True
    candidates=np.flatnonzero(free[BL].all(1))
    if len(candidates)<=len(B) or len(candidates)>1300:
        return 'screen',len(B),len(candidates),None
    # Conditional search requires some new donor. Dot comparisons in
    # a conservative float64 band are resolved by integer squares.
    V=F[candidates];G=V@V.T
    edge=np.triu(G>.5+1e-12,1)
    for j,k in zip(*np.where(np.triu(abs(G-.5)<=1.0001e-12,1))):
        x,y=Y[candidates[j]],Y[candidates[k]]
        p=sum(int(u)*int(v) for u,v in zip(x,y))
        edge[j,k]=p>0 and 4*p*p>N[candidates[j]]*N[candidates[k]]
    mod=cp_model.CpModel()
    yd=[mod.NewBoolVar('') for _ in candidates]
    xd={j:mod.NewBoolVar('') for j in sorted(B)}
    for j,i in enumerate(candidates):
        js=np.flatnonzero(edge[j])
        if len(js):mod.AddBoolAnd([yd[k].Not() for k in js]).OnlyEnforceIf(yd[j])
        mod.AddBoolAnd([xd[r] for r in BL[i,:COST[i]]]).OnlyEnforceIf(yd[j])
    mod.Add(sum(yd[k] for k,n in enumerate(candidates) if kind[n]>0)>=1)
    mod.Add(sum(yd)-sum(xd.values())>=1)
    sol=cp_model.CpSolver()
    sol.parameters.max_time_in_seconds=args.seconds
    sol.parameters.num_search_workers=1
    sol.parameters.random_seed=seed+11
    st=sol.Solve(mod)
    if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        j=candidates[np.flatnonzero([sol.BooleanValue(v) for v in yd])]
        block=np.unique(g[j].indices)
        return sol.StatusName(st),len(B),len(candidates),(j,block)
    return sol.StatusName(st),len(B),len(candidates),None

def main():
    global args, Y, F, N,kind,g,tr,BL,COST,padding,focus
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('pool',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--trials',type=int,default=760);p.add_argument('--seconds',type=float,default=1.5)
    p.add_argument('--workers',type=int,default=12);p.add_argument('--seed',type=int,default=23088)
    args=p.parse_args()
    q=np.load(args.pool)
    Y=q['donors'];COST=q['degree'];J=q['blockers'];kind=q['kind']
    N=[sum(int(v)**2 for v in y) for y in Y]
    F=Y/np.sqrt(np.asarray(N,dtype='f8'))[:,None]
    g=csr_matrix((np.ones(len(J),'i1'),J,np.r_[0,np.cumsum(COST)]),shape=(len(Y),210108))
    tr=g.T.tocsr()
    w=int(COST.max());BL=np.full((len(Y),w),g.shape[1],dtype='i4')
    padding=w-COST
    for i,n in enumerate(COST):
        BL[i,:n]=g.indices[g.indptr[i]:g.indptr[i+1]]
    focus=np.flatnonzero((COST<=9)&(kind>0))
    print('input',len(Y),'new pivots',len(focus),flush=True)
    seen=Counter()
    with get_context('fork').Pool(args.workers) as pool:
        for i,(tag,n,k,win) in enumerate(pool.imap_unordered(attempt,range(args.trials),chunksize=1)):
            seen[tag]+=1
            if i%50==0:
                print(i,tag,n,k,dict(seen),flush=True)
            if win is not None:
                rows,omit=win
                np.savez_compressed(args.output,remove=omit,integer_rays=Y[rows])
                print('gain',len(rows)-len(omit),n,k,dict(seen),flush=True)
                pool.terminate()
                return
    print('complete',args.trials,dict(seen),flush=True)
if __name__=='__main__':main()
