"""Experimental full-dimensional guard peeling, not a certificate."""
import argparse
import json
from pathlib import Path
import numpy as np
from numba import njit
from scipy.optimize import minimize

ROOT2 = np.sqrt(128)


def unit(x):
    return x / np.linalg.norm(x, axis=1, keepdims=True)


@njit(cache=True)
def active(flat, ref, p, q, stop, pm, qm, fixed, margin, penalty, exponent):
    n, d = ref.shape
    y = flat.reshape((n, d))
    x = np.empty_like(y)
    scale = np.empty(n)
    out = 0.
    grad = np.zeros_like(y)
    for i in range(n):
        norm = 0.
        for k in range(d):
            norm += y[i,k]*y[i,k]
        scale[i] = 1./np.sqrt(norm)
        for k in range(d):
            x[i,k] = y[i,k]*scale[i]
            shift = x[i,k]-ref[i,k]
            out += penalty*shift*shift
            grad[i,k] = 2*penalty*shift
    for j in range(len(p)):
        u,v = p[j],q[j]
        dot = -.5+margin
        for k in range(d):
            dot += x[u,k]*fixed[v,k]
        if dot > 0.:
            factor=(dot*(-exponent))**4 if exponent < 0 else 0.
            wt=1.+3.*factor if exponent<0 else (1.+exponent*dot)
            out+=dot*dot*(1.+factor if exponent<0 else 1.+(2./3.)*exponent*dot)
            for k in range(d):
                grad[u,k] += 2*dot*wt*fixed[v,k]
    for j in range(len(pm)):
        u,v = pm[j],qm[j]
        dot = -.5+margin
        for k in range(d):
            dot += x[u,k]*x[v,k]
        if dot > 0.:
            factor=(dot*(-exponent))**4 if exponent < 0 else 0.
            wt=1.+3.*factor if exponent<0 else (1.+exponent*dot)
            out+=dot*dot*(1.+factor if exponent<0 else 1.+(2./3.)*exponent*dot)
            for k in range(d):
                grad[u,k] += 2*dot*wt*x[v,k]
                grad[v,k] += 2*dot*wt*x[u,k]
    for i in range(n):
        projection = 0.
        for k in range(d):
            projection += grad[i,k]*x[i,k]
        for k in range(d):
            grad[i,k] = (grad[i,k] - projection*x[i,k])*scale[i]
    return out, grad.ravel()


def scan(X, Y, threshold):
    a, b = [], []
    Af = np.ascontiguousarray(X, dtype='f')
    Bf = np.ascontiguousarray(Y.T, dtype='f')
    for idx in range(0, len(X), 32):
        i,j = np.nonzero(Af[idx:idx+32] @ Bf > threshold-6e-7)
        a.append(idx+i); b.append(j)
    i,j = np.concatenate(a),np.concatenate(b)
    e = np.einsum('ij,ij->i', X[i], Y[j])
    ok = e > threshold
    return i[ok],j[ok],e[ok]


def schedule(z, w, a, rng):
    d = a.dimension
    I = z['retiled' if a.variant else 'integer']
    old = np.r_[I/ROOT2, z['frac']/z['den'][:, None]/ROOT2]
    special = None
    if a.prepared:
        q=np.load(a.prepared)
        ids=q['release'][:a.expand] if 'release' in q else np.array([],dtype='i8')
        return old,ids,q['new'],q['drop']
    if a.split:
        k=np.array([0,2,4,5,6,10,11,23,24,25,26])
        outside=np.setdiff1d(np.arange(d),k)
        inside=~np.any(old[:,outside],axis=1)
        core=np.flatnonzero(inside)
        ids=core if a.whole else np.flatnonzero(np.any(old[:,24:],axis=1)&
                                                (np.sum(old[:,24:]**2,axis=1)>=.49))
        near=scan(old[ids],old,.48)
        counts=np.bincount(near[0],minlength=len(ids))
        ord=np.argsort(counts+rng.uniform(0,5,len(counts)))
        k=int(rng.choice(ord[:min(len(ord),20+a.seed%70)]))
        center=old[ids[k]]
        near_i=near[1][near[0]==k]
        neigh=old[near_i[near_i!=ids[k]]]
        normals=neigh-(neigh@center)[:,None]*center
        ev,vec=np.linalg.eigh(normals.T@normals+100*np.outer(center,center))
        v=vec[:,0]+.25*rng.normal(0,.15,d)
        v-=v@center*center;v=unit(v[None,:])[0]
        if a.seed%3==0:
            amp=.18
        elif a.seed%3==1:
            amp=.30
        else:
            amp=.47
        q=np.sqrt(1-amp**2)*center+amp*v
        moved=old[ids].copy()
        moved[k]=np.sqrt(1-amp**2)*center-amp*v
        if not a.whole:
            ext=np.setdiff1d(near_i,ids)
            ext=ext[rng.permutation(len(ext))[:28]]
            ids=np.r_[ids,ext];moved=np.r_[moved,old[ext]]
        print(json.dumps(dict(old_idx=int(ids[k]),contact=int(counts[k]),amp=amp,seed=a.seed)),flush=True)
        return old,ids,q[None,:],None,moved
    if a.restore:
        q=np.load(a.restore)
        roots=unit(q['missing'].astype(float))
        j=q['indptr']
        free=q['blockers']
        outside=np.setdiff1d(np.arange(d),np.array([0,2,4,5,6,10,11,23]+list(range(24,d))))
        core=np.sum(roots[:,outside]**2,axis=1)<1e-14
        if d==26:
            plausible=np.flatnonzero(np.diff(j)<=np.diff(j).min()+10)
        elif a.seed%4!=3:
            plausible=np.flatnonzero(core)
        else:
            plausible=np.flatnonzero(~core)
        if a.restart:
            p=np.load(a.restart)
            ref=p['new']/ROOT2
            m=np.max(roots[plausible]@ref.T,axis=1)
            plausible=plausible[m<.995]
        if a.seed%4 in (0,1):
            order=np.argsort(np.diff(j)[plausible]+rng.uniform(0,2,len(plausible)))
            plausible=plausible[order[:max(16,len(plausible)//3)]]
        chosen=rng.choice(plausible,a.add,replace=False)
        y=roots[chosen].copy()
        if a.seed%3==1:
            y[:,24:]=rng.normal(0,.015,y[:,24:].shape)
            y=unit(y)
        extra=np.unique(np.concatenate([free[j[i]:j[i+1]] for i in chosen]))
        if a.restart:
            oldids=p['ids']
            special=p['drop'].astype('i8')
            mask=np.ones(len(old),bool); mask[oldids]=False; mask[special]=False
            other=np.flatnonzero((~np.any(old[:,outside],axis=1))&mask) if a.whole else extra[mask[extra]]
            ids=np.r_[oldids,other]
            count=len(ref)-len(oldids)
            moved=np.r_[ref[count:],old[other]]
            free_seed=np.r_[ref[:count],y]
        else:
            other=np.flatnonzero(~np.any(old[:,outside],axis=1)) if a.whole else np.array([],dtype='i8')
            ids=np.union1d(extra,other)
            moved=old[ids].copy()
            free_seed=y
            if d==27 and a.seed%3!=0:
                for r in y:
                    inner=moved@r
                    match=inner>.54
                    longitude=unit(moved[match]-inner[match,None]*r)
                    new_radius=.5+rng.uniform(-.02,.09)
                    moved[match]=new_radius*r+np.sqrt(1-new_radius**2)*longitude
            if d==26 and a.seed%3==0:
                moved=unit(moved+rng.normal(0,.032,moved.shape))
        print(json.dumps(dict(seed=a.seed,roots=chosen.tolist(),new=len(free_seed),
                              initial_guards=len(ids),preloaded=bool(a.restart))),flush=True)
        return old,ids,free_seed,special,moved
    if d == 26 and not a.bank:
        archived=Path(__file__).resolve().parent/'data'
        blocks=w/'v2/data/d26_blocks.json'
        if not blocks.is_file():
            blocks=archived/'d26_blocks.json'
        b = json.loads(blocks.read_text())
        ids = np.array(b['kernel_coordinate_indices'])
        F = np.array(b['frame_rows'], dtype='i8')
        assert np.array_equal(F @ F.T, 128*np.eye(10))
        near=w/f'add104_{a.seed%6}.npy'
        if not near.is_file():
            near=archived/near.name
        Y = np.load(near)
        if a.seed>=6:
            Y = unit(Y + rng.normal(0,.009,Y.shape))
        y = np.zeros((len(Y), d)); y[:,ids] = Y @ F/ROOT2
        outside = np.ones(d, bool); outside[ids] = False
        rm = np.flatnonzero(~np.any(old[:,outside], axis=1))
        assert len(rm) == 348
        n = len(I)
        assert np.all(rm[-104:] == np.arange(n,n+104))
        existing = rm[:-104] if not a.keep_244 else np.array([], dtype='i8')
        special = np.arange(n,n+104)
        return old, existing, y, special
    if d == 27 and a.kernel27:
        k=np.array([0,2,4,5,6,10,11,23,24,25,26])
        inside=~np.any(old[:,np.setdiff1d(np.arange(d),k)],axis=1)
        ids=np.flatnonzero(inside)
        chart=old[ids][:,k]
        assert len(chart)==476
        ext=np.unique(old[~inside][:,k],axis=0)
        templates=[]
        for ff in sorted(w.glob('fluid_27_*.npz')):
            q=np.load(ff)
            templates.append(q['new'][-1:])
        if a.from26:
            rays=np.load(a.from26)['integer_rays']
            v=unit(rays[:,k[:10]].astype(float))
            for u,vv in [(8,9),(8,10),(9,10),(10,9),(10,8),(9,8)]:
                q=np.zeros((len(v),11));q[:,:8]=v[:,:8]
                q[:,u]=v[:,8];q[:,vv]=v[:,9]
                templates.append(q)
        bb=z['bank']; take=~np.any(bb[:,np.setdiff1d(np.arange(d),k)],axis=1)
        templates.append(bb[take][:,k]/ROOT2)
        templates.append(unit(rng.normal(0,1,(3000,11))))
        b=unit(np.concatenate(templates))
        b=b[np.all(np.isfinite(b),axis=1)]
        cent=chart@b.T
        ex=ext@b.T
        violation=np.maximum(cent-.5,0)
        score=.6*np.max(violation,axis=0)+.2*np.sum(violation**2,axis=0)+np.maximum(ex.max(0)-.5,0)*2
        score[cent.max(0)>.995]=100
        seq=np.argsort(score)
        j=seq[a.seed] if a.seed<7 else rng.choice(seq[:80])
        q=np.zeros((1,d));q[:,k]=b[j]
        print(json.dumps(dict(seed=a.seed,section_initial=float(score[j]),max_section=float(cent[:,j].max()),
                              max_exterior=float(ex[:,j].max()))),flush=True)
        return old,ids,q,special
    bank = np.unique(z['bank'], axis=0)
    # Dense incumbent exterior versus off-shell donor bank. Look on both sides
    # of the active set and also count Leech blockers before picking a start.
    b = bank/ROOT2
    tail = np.flatnonzero(np.any(old[:,24:],axis=1))
    i,j,h = scan(b, old[tail], .5+2e-8)
    ct = np.bincount(i,minlength=len(b))
    m = np.zeros(len(b))
    np.maximum.at(m,i,h)
    feasible = np.flatnonzero((ct>0)&(ct<=a.toll)&(m<.975))
    assert len(feasible)>0, (a.toll,int(ct.min()))
    k,l,v = scan(b[feasible], old, .498)
    c = np.bincount(k,weights=(v>.5000001),minlength=len(feasible))
    peak = np.zeros(len(feasible)); np.maximum.at(peak,k,v)
    e = np.bincount(k,weights=(np.maximum(v-.5,0)**2),minlength=len(feasible))
    r = np.argsort(peak+.45*e+.012*c)
    if a.seed < 4:
        s = r[a.seed]
    else:
        s = rng.choice(r[:min(len(r),a.seed*8)])
    hot = (k==s)&(v>.5000001)
    ids = np.unique(l[hot]); idx = feasible[s]
    print(json.dumps(dict(donor=bank[idx].tolist(), price=len(ids),
                          maximum=float(peak[s]), prefilter=len(feasible))),flush=True)
    return old, ids, b[idx:idx+1], special


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dimension',type=int)
    parser.add_argument('input',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--oldrun',type=Path,default=Path('/tmp/kiss-rebuild-dec04'))
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--variant',action='store_true')
    parser.add_argument('--bank',action='store_true')
    parser.add_argument('--prepared',type=Path)
    parser.add_argument('--split',action='store_true')
    parser.add_argument('--clamp',type=float,default=0.)
    parser.add_argument('--peak-weight',type=float,default=0.)
    parser.add_argument('--restore',type=Path)
    parser.add_argument('--restart',type=Path)
    parser.add_argument('--add',type=int,default=1)
    parser.add_argument('--whole',action='store_true')
    parser.add_argument('--kernel27',action='store_true')
    parser.add_argument('--from26',type=Path)
    parser.add_argument('--keep-244',action='store_true')
    parser.add_argument('--toll',type=int,default=2)
    parser.add_argument('--expand',type=int,default=24)
    parser.add_argument('--rounds',type=int,default=15)
    parser.add_argument('--iters',type=int,default=450)
    a = parser.parse_args()
    rng = np.random.default_rng(814513+a.seed)
    z = np.load(a.input)
    start = schedule(z, a.oldrun, a, rng)
    old, ids, new, dropped = start[:4]
    active_mask = np.zeros(len(old),bool); active_mask[ids] = True
    if dropped is not None:
        active_mask[dropped] = True
    X = np.r_[new,start[4] if len(start)==5 else old[ids]]
    count = len(new)
    best = 1.
    for turn in range(a.rounds):
        Yids = np.flatnonzero(~active_mask)
        M = old[Yids]
        edge = max(.466,.485-.0016*turn) if not a.clamp else .5-5.8*a.clamp
        u,v,_ = scan(X,M,edge)
        # Freeze neighbours outside the active set individually, not their
        # projections onto the old 10D or 11D kernel.
        k,v = np.unique(v,return_inverse=True)
        Q = M[k]
        rr,ss = np.triu_indices(len(X),1)
        if turn:
            keep = np.einsum('ij,ij->i',X[rr],X[ss])>.45
            rr,ss = rr[keep],ss[keep]
        ref = np.r_[new,old[ids]]
        margin = .00001
        exp = -a.peak_weight if a.peak_weight else (70. if turn%4 in (2,3) else 12.)
        args = (ref,u,v,0,rr,ss,Q,margin,3e-7,exp)
        bounds=list(zip(X.ravel()-a.clamp,X.ravel()+a.clamp)) if a.clamp else None
        fit = minimize(active, np.ascontiguousarray(X.ravel()), args=args, jac=True, method='L-BFGS-B',
                       bounds=bounds,
                       options={'maxiter':a.iters,'ftol':2e-16,'gtol':3e-9,'maxcor':18})
        X = unit(fit.x.reshape(X.shape))
        r,s = np.triu_indices(len(X),1); peer=(X@X.T)[r,s].max(initial=-1)
        u,v,dots = scan(X,M,.49998)
        maxdot = max(peer,dots.max(initial=-1))
        rec = dict(round=turn,free=len(X),outside_edges=len(args[1]),peer=float(peer),
                   exterior=float(dots.max(initial=-1)),violating=int(np.count_nonzero(dots>.5)),
                   maxdot=float(maxdot),loss=float(fit.fun),nit=fit.nit)
        print(json.dumps(rec),flush=True)
        if maxdot<best:
            best=maxdot
            np.savez_compressed(a.output,new=X*ROOT2,keep=~active_mask,ids=ids,drop=dropped if dropped is not None else [], maximum=best)
        if maxdot<.5-2e-8:
            break
        # Peel the cage by price, not radial distance. Promote blockers that
        # carry much of the residual stress into the ambient optimization.
        jj = np.flatnonzero(dots>.500000002)
        if not len(jj):
            jj = np.arange(len(dots))
        if not len(jj):
            continue
        vs = v[jj]; unique, rev = np.unique(vs,return_inverse=True)
        pr = np.bincount(rev,weights=np.maximum(3e-8,dots[jj]-.5)**1.4)
        sz = min(len(unique),a.expand)
        added = Yids[unique[np.argsort(pr)[-sz:]]]
        active_mask[added] = True
        X = np.r_[X,old[added]]
        ids = np.r_[ids,added]


if __name__ == '__main__':
    main()
