"""Solve the only components of a priced union that can give a gain."""
import argparse
from collections import Counter
import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix, bmat
from scipy.sparse.csgraph import maximum_bipartite_matching, breadth_first_order, connected_components
from fusion import graph, iscore, keys, normcheck

def load(a):
    t = np.load(a.pool)
    x,y,c,m = (t[k] for k in ('anchor','points','core','remaining'))
    jj=t['blockers']; dl=t['degrees']
    g=csr_matrix((np.ones(len(jj),dtype='i1'),jj,np.r_[0,np.cumsum(dl)]),shape=(len(y),len(x)))
    return x,y,c,m,g

def reach(g):
    mt=maximum_bipartite_matching(g,perm_type='column')
    ok=mt>=0
    rev=np.full(g.shape[1],-1,dtype='i4')
    rev[mt[ok]]=np.flatnonzero(ok)
    done=np.zeros(g.shape[0],bool)
    ordered=np.flatnonzero(~ok).tolist()
    done[ordered]=True
    for j in ordered:
        yy=rev[g.indices[g.indptr[j]:g.indptr[j+1]]]
        for k in yy:
            assert k>=0
            if not done[k]:
                ordered.append(int(k))
                done[k]=True
    have = np.unique(g[done].indices)
    assert len(ordered)-len(have)==np.count_nonzero(~ok)
    # Unreachable donors are assigned to distinct incumbent rows that are
    # not blocked by ANY reachable donor. Dropping unreachable donors can
    # therefore never decrease an improvement over the entire input.
    assert not np.isin(mt[~done],have).any()
    return done,have

def grouping(g):
    unpriced,own=reach(g)
    rid=np.flatnonzero(unpriced)
    if not len(rid):
        return []
    xg=g[rid][:,own]
    # Weak connectivity under shared incumbent costs. Intercomponent
    # conflicts can only shrink a union, not make new improvement possible.
    inter=bmat([[None,xg],[xg.T,None]],format='csr')
    count,comp=connected_components(inter,directed=False)
    comp=comp[:len(rid)]
    return [(rid[comp==i],np.unique(xg[comp==i].indices)) for i in range(count) if (comp==i).any()]

def solve(x,y,g,a,c=None):
    nodes,own=reach(g)
    ii=np.flatnonzero(nodes)
    print(json.dumps(dict(donors=len(g.indptr)-1,alternating=len(ii),owners=len(own),
                         deficiency=len(ii)-len(own),degrees=np.bincount(np.diff(g[ii].indptr)).tolist())),flush=True)
    if not len(ii):
        return
    from ortools.sat.python import cp_model
    for group,iown in grouping(g):
        if len(group)>a.max_component:
            print(json.dumps(dict(state='COMPONENT_LIMIT',component=len(group),costs=len(iown))),flush=True)
            continue
        gy=y[group]; gg=g[group]; bl=np.unique(gg.indices)
        conflicts=graph(gy,gy,c[group],c[group]) if c is not None else graph(gy,gy,np.zeros(len(group),bool),np.zeros(len(group),bool))
        model=cp_model.CpModel()
        yd=[model.NewBoolVar('') for _ in group]
        xd=[model.NewBoolVar('') for _ in bl]
        penalty=np.searchsorted(bl,gg.indices)
        for i,v in enumerate(yd):
            ids=penalty[gg.indptr[i]:gg.indptr[i+1]]
            if len(ids):
                model.AddBoolAnd([xd[j] for j in ids]).OnlyEnforceIf(v)
            conflict=conflicts.indices[conflicts.indptr[i]:conflicts.indptr[i+1]]
            above=conflict[conflict>i]
            if len(above):
                model.AddBoolAnd([yd[j].Not() for j in above]).OnlyEnforceIf(v)
        score=sum(yd)-sum(xd)
        model.Add(score>=1)
        if a.optimise:
            model.Maximize(score)
        solver=cp_model.CpSolver()
        solver.parameters.num_search_workers=a.workers
        solver.parameters.max_time_in_seconds=a.seconds
        solver.parameters.random_seed=a.seed
        s=solver.Solve(model)
        record=dict(state=solver.StatusName(s),component=len(group),costs=len(bl),
                    conflict_edges=int((conflicts.nnz-np.count_nonzero(conflicts.diagonal()))//2))
        if s in (cp_model.OPTIMAL,cp_model.FEASIBLE):
            chosen=np.flatnonzero([solver.BooleanValue(v) for v in yd])
            remove=np.unique(gg[chosen].indices)
            rr=gy[chosen]
            assert len(rr)-len(remove)>0
            assert np.count_nonzero(conflicts[chosen][:,chosen].toarray()-np.diag(conflicts[chosen][:,chosen].diagonal()))==0
            keep=np.ones(len(x),bool);keep[remove]=False
            final=np.r_[x[keep],rr]
            np.savez_compressed(a.output,points=final,remove=remove,add=rr)
            record.update(gain=len(rr)-len(remove),new_total=len(final),added=len(rr))
        print(json.dumps(record),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('pool',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--seconds',type=int,default=300)
    p.add_argument('--max-component',type=int,default=6000)
    p.add_argument('--workers',type=int,default=8)
    p.add_argument('--seed',type=int,default=3191)
    p.add_argument('--optimise',action='store_true')
    a=p.parse_args()
    x,y,c,m,g=load(a)
    solve(x,y[m],g[m],a,c[m])

if __name__=='__main__':
    main()
