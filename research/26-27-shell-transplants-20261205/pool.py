"""Combine independent donor frames, first relax all donor-donor conflicts."""
import argparse
from collections import Counter
import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from fusion import graph, keys, normcheck

def load(d, folder, degree):
    anchor = np.load(folder/f'anchor{d}.npz')
    a,core = anchor['points'],anchor['core']
    pts, cr, lens, blocked = [],[],[],[]
    for file in sorted(folder.glob(f'{d}_*.npz')):
        t=np.load(file); dl=t['degree']; take=dl<=degree
        off=np.r_[0,np.cumsum(dl)]
        mask=np.repeat(take,dl)
        pts.append(t['incoming'][take]); cr.append(t['core'][take]); lens.append(dl[take]); blocked.append(t['blockers'][mask])
    y0, c0, l0, j0 = map(np.concatenate,(pts,cr,lens,blocked))
    _,i = np.unique(keys(y0),return_index=True)
    y,c = y0[i],c0[i]
    r = csr_matrix((np.ones(len(j0),'i1'),j0,np.r_[0,np.cumsum(l0)]),shape=(len(y0),len(a)))
    g=r[i]
    print(json.dumps(dict(d=d,raw=len(y0),distinct=len(y),root_donors=int(c.sum()),
                         degrees=np.bincount(np.diff(g.indptr)).tolist())),flush=True)
    return a,core,y,c,g

def peel(y, g):
    co=g.T.tocsr()
    active=np.ones(len(y),bool); assigned=np.full(len(y),-1,dtype='i4')
    touched = np.flatnonzero(np.diff(co.indptr))
    todo=list(touched[np.argsort(-np.diff(co.indptr)[touched])])
    from itertools import combinations
    while todo:
        j=todo.pop()
        ns=co.indices[co.indptr[j]:co.indptr[j+1]]
        ns=ns[active[ns]]
        if not len(ns): continue
        v=y[ns].astype('i8')
        checks=v[:,:-1] @ v[:,:-1].T > 64*v[:,-1,None]*v[:,-1]
        if checks.all():
            active[ns]=False; assigned[ns]=j
            new=g[ns].indices
            todo.extend(np.unique(new))
    return active,assigned

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int)
    p.add_argument('folder',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--degree',type=int,default=8)
    p.add_argument('--replay',action='store_true')
    a=p.parse_args()
    x,xc,y,yc,g = load(a.dimension,a.folder,a.degree)
    if a.replay:
        assert normcheck(y)
        check=graph(x,y,xc,yc)
        assert (check!=g).nnz==0
    covered = maximum_bipartite_matching(g,perm_type='column')
    print(json.dumps(dict(global_bipartite_unpriced=int((covered==-1).sum()))),flush=True)
    remain, assignment = peel(y,g)
    if remain.any():
        ids=np.flatnonzero(remain)
        gg=g[ids]
        covered=maximum_bipartite_matching(gg,perm_type='column')
        print(json.dumps(dict(peeled=int((~remain).sum()), remaining=len(ids),
                             owners=len(np.unique(gg.indices)), matching_deficiency=int((covered==-1).sum()))),flush=True)
    else:
        ids=np.array([],dtype='i4'); gg=g[ids]
        print(json.dumps(dict(peeled=len(y), remaining=0, matching_deficiency=0)),flush=True)
    np.savez_compressed(a.output, anchor=x, points=y, core=yc, degrees=np.diff(g.indptr),
                        blockers=g.indices, remaining=remain, peeled_assignment=assignment)

if __name__=='__main__':
    main()
