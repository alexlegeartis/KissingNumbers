"""Joint cardinality optimization of a whole central code and mutable exterior banks."""

import argparse
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import time

import numpy as np
from ortools.sat.python import cp_model

from lns import Model


def chart_compatible(a, b, weight):
    n = (a*a*weight).sum(1)
    m = (b*b*weight).sum(1)
    g = (a*weight) @ b.T
    return (g <= 0) | (4*g*g <= n[:, None]*m)


def donor_bank(k, dimension, support_min, support_max):
    yield from k['stock']
    width = k['stock'].shape[1]
    for size in range(support_min, support_max+1):
        sign = np.array(list(product((-1, 1), repeat=size)), dtype=np.int16)
        for cols in combinations(range(width), size):
            v = np.zeros((len(sign), width), dtype=np.int16)
            v[:,cols] = sign
            yield from v
    if dimension == 26:
        # Novel 5- and 6-coordinate families with close-to-flat amplitudes.
        for size in (5, 6):
            sign = np.array(list(product((-1, 1), repeat=size)), dtype=np.int16)
            for cols in combinations(range(width), size):
                for small in range(size):
                    v = np.zeros((len(sign), width), dtype=np.int16)
                    q = 4*sign
                    q[:,small] = 3*sign[:,small]
                    v[:,cols] = q
                    yield from v


def raw_to_ray(g, f, w):
    v = g @ f.T
    return v // np.gcd.reduce(abs(v), axis=1)[:,None]


def setup(args, native):
    with np.load(args.kernel, allow_pickle=False) as archive:
        k = {f: archive[f] for f in archive.files}
    weight, f, hard, stock = [k[n] for n in ('weights','f','fixed','stock')]
    old_count = len(stock)
    oldset = set(map(tuple, stock))
    # Include all distinct signed supports, not only complete support banks.
    raw = np.unique(np.array(list(donor_bank(k, native.d, args.min_support, args.max_support)),
                             dtype=np.int64), axis=0)
    ex = set(tuple(int(t) for t in a) for a in raw)
    a = np.r_[stock, np.array(sorted(ex-oldset), dtype=np.int64)]
    n = (a*a*weight).sum(1)
    h = (a*weight) @ hard.T
    valid = np.all((h<=0) | (h*h<=4*n[:,None]), axis=1)
    assert valid[:old_count].all()
    a, n = a[valid], n[valid]
    print('central support menu', len(a), 'stock', old_count,'hard normals',len(hard),flush=True)
    old_native_v = native.rows[native.held].astype(np.int64) @ f.T
    # Price candidates against existing native states. The score is a real
    # comparison in the unsquared scale before clearing a positive radical.
    g = (a*weight) @ old_native_v.T
    bad = (g>0) & (g*g > (64*native.scale)**2*n[:,None])
    assert not bad[:old_count].any()
    cls = native.cls[native.held]
    bad_class = np.array([bad[:,cls==c].any(1) for c in native.classes]).T
    m = [int.from_bytes(b, 'little') for b in np.packbits(bad_class, axis=1, bitorder='little')]
    c = bad_class.sum(1)
    still = (c <= args.cap)
    a,n = a[still],n[still]
    mis = np.flatnonzero(still)
    b = [m[i] for i in mis]
    p = native.paid[np.any(native.paid[:,native.j] != 0,axis=1)]
    score = (a*weight) @ (p[:,native.k].astype(np.int64) @ f.T).T
    paid = (score>0) & (score*score>4096*n[:,None])
    assert not paid[:old_count].any()
    print('native blocker classes', Counter(c[still][old_count:].tolist()),
          'paid exterior counts', Counter(paid[old_count:].sum(1).tolist()).most_common(10),flush=True)
    return a, n, b, p, paid, weight, f, old_count


def solve(native, scope, args, data):
    a,n,k_masks,p,pbad,w,f,old_count = data
    donors = np.fromiter((i for i,m in enumerate(k_masks) if m & scope == m),dtype=np.int64)
    if len(donors) == old_count:
        return 'no_central_donor', 0
    centers = a[donors]
    rad = n[donors]
    q = native.fill(scope)
    if len(q)+len(donors)>args.max_rows:
        return 'too_large', 0
    v = native.rows[q]
    group = native.cls[q]
    paid_native = native.paid_conflicts[q][:,np.any(native.paid[:,native.j]!=0,axis=1)]
    paid_kernel = pbad[donors]
    affected = paid_native.any(0)|paid_kernel.any(0)
    xp = np.flatnonzero(affected)
    model = cp_model.CpModel()
    A = [model.new_bool_var('') for _ in q]
    B = [model.new_bool_var('') for _ in donors]
    P = [model.new_bool_var('') for _ in xp]
    old_native = int(native.old[q].sum())
    bsize = old_count+len(P)+native.weight*old_native
    model.add(sum(B)+sum(P)+native.weight*sum(A)>=bsize+1)
    for g in np.unique(group):
        r = np.flatnonzero(group == g)
        if len(r):
            size = sum(A[j] for j in r)
            model.add(size <= 2*(native.d-16))
            index = {tuple(v[j]):j for j in r}
            active_pairs = []
            for j in r:
                h=index.get(tuple(-v[j]),-1)
                if h>j:
                    both=model.new_bool_var('')
                    model.add_implication(both,A[j]); model.add_implication(both,A[h]); active_pairs.append(both)
            model.add(sum(active_pairs)>=2*size-3*(native.d-16))
    # Native/native exact dot products use a common scaling factor.
    vf = v.astype(np.float32)
    for start in range(0,len(v),128):
        slab = slice(start,start+128)
        bad = vf[slab]@vf[start:].T+native.pair_scale*native.cross[group[slab,None],group[None,start:]] > 64*native.pair_scale
        for i,line in enumerate(np.triu(bad,1),start):
            j=np.flatnonzero(line)+start
            if len(j):model.add_bool_and([~A[t] for t in j]).only_enforce_if(A[i])
    good = chart_compatible(centers, centers, w)
    for i,line in enumerate(np.triu(~good,1)):
        j=np.flatnonzero(line)
        if len(j):model.add_bool_and([~B[t] for t in j]).only_enforce_if(B[i])
    g=(centers*w) @ (v.astype(np.int64)@f.T).T
    bad=(g>0)&(g*g > (64*native.scale)**2*rad[:,None])
    for i,line in enumerate(bad):
        j=np.flatnonzero(line)
        if len(j):model.add_bool_and([~A[t] for t in j]).only_enforce_if(B[i])
    for qidx,i in enumerate(xp):
        forbidden=[~A[j] for j in np.flatnonzero(paid_native[:,i])]
        forbidden += [~B[j] for j in np.flatnonzero(paid_kernel[:,i])]
        if len(forbidden):model.add_bool_and(forbidden).only_enforce_if(P[qidx])
    for i,var in enumerate(A):model.add_hint(var,bool(native.old[q[i]]))
    for i,var in enumerate(B):model.add_hint(var,bool(donors[i]<old_count))
    for var in P:model.add_hint(var,True)
    solver=cp_model.CpSolver()
    solver.parameters.num_search_workers=args.workers
    solver.parameters.max_time_in_seconds=args.seconds
    solver.parameters.random_seed=args.seed
    ans=solver.solve(model)
    if ans not in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        return solver.status_name(ans),0
    ni=q[[solver.boolean_value(var) for var in A]]
    ka=centers[[solver.boolean_value(var) for var in B]]
    chose=np.zeros(len(p),dtype=bool)
    chose[~affected]=True
    chose[xp]=[solver.boolean_value(var) for var in P]
    hold_native = native.held[[not (scope>>native.map_class[int(c)])&1 for c in native.cls[native.held]]]
    t, an, ad = native.expand(np.r_[ni,hold_native], np.zeros(len(native.paid),dtype=bool))
    total=len(t)+len(an)+len(ka)+int(chose.sum())
    assert total>native.baseline
    np.savez_compressed(args.output,points=np.r_[t,p[chose]],fraction_numerators=an,
                        fraction_denominators=ad,section=ka,frame=f,metric=w,section_coordinates=native.k)
    print('RECORD CANDIDATE',total,'native amended',len(ni)-old_native,'central',len(ka),'lost literal',int((~chose).sum()),flush=True)
    return solver.status_name(ans),total-native.baseline


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('model',type=Path);p.add_argument('kernel',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--seed',type=int,default=5)
    p.add_argument('--min-support',type=int,default=3);p.add_argument('--max-support',type=int,default=6)
    p.add_argument('--min-scope',type=int,default=3);p.add_argument('--max-scope',type=int,default=25)
    p.add_argument('--cap',type=int,default=14);p.add_argument('--seconds',type=int,default=12)
    p.add_argument('--trials',type=int,default=45);p.add_argument('--workers',type=int,default=2)
    p.add_argument('--max-rows',type=int,default=3500)
    a=p.parse_args(); n=Model(a.model);d=setup(a,n)
    rng=np.random.default_rng(a.seed)
    c=Counter(d[2][d[-1]:]);r=Counter();s=set()
    if not c:
        raise SystemExit('No donors in blocker cap')
    masks=sorted(c,key=lambda q:(q.bit_count(),-c[q],q));seen=len(masks)
    lo=[m for m in masks if m.bit_count()<=a.max_scope]
    t0=time.monotonic()
    print('distinct central blocker sets',seen,'usable',len(lo),flush=True)
    for i in range(a.trials):
        if i<len(lo) and i<8:
            scope=lo[i]
        else:
            scope=int(lo[int(rng.integers(len(lo)))])
            target=int(rng.integers(a.min_scope,a.max_scope+1))
            for _ in range(30):
                if scope.bit_count()>=target:break
                m=int(lo[int(rng.integers(len(lo)))])
                if (scope|m).bit_count()<=target:scope|=m
            while scope.bit_count()<target:scope|=1<<int(rng.integers(n.width))
        if scope in s:continue
        s.add(scope)
        status,gain=solve(n,scope,a,d);r[status]+=1
        print(i,'banks',scope.bit_count(),status,'gain',gain,'seconds',round(time.monotonic()-t0,1),flush=True)
        if gain>0:break
    print(dict(r),flush=True)


if __name__=='__main__':main()
