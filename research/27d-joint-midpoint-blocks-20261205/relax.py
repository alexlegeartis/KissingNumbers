"""Move signed midpoint bodies, tails, and actual guards in ambient 27D."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'26-27-shell-transplants-20261205'))
from ambient import active, scan, unit


def key(a):return np.ascontiguousarray(a,dtype='i2').view('V54').ravel()


def fit(job):
    j,choice,pay,seed=job
    rng=np.random.default_rng(seed)
    a=ARGS;Y=DONORS[choice]
    removed=np.zeros(len(STOCK),bool)
    removed[pay]=True
    _,k,_=scan(Y,BASE,.49999)
    literal=IX[np.unique(k)];literal=literal[~removed[literal]]
    x0=STOCK[literal]
    if seed%3==0:
        z=Y@x0.T;u=np.argmax(z,axis=0);p=np.max(z,axis=0)
        m=p>.501
        x0=x0.copy();x0[m]=unit(x0[m]-.28*(p[m]-.5)[:,None]*Y[u[m]])
    if seed%3==1:
        Y=unit(Y+rng.normal(0,.006,Y.shape))
    changed=np.r_[Y,x0]
    done=removed.copy();done[literal]=True
    best=1.;results=[]
    for r in range(a.rounds):
        k0=np.flatnonzero(~done);F=STOCK[k0]
        u,v,_=scan(changed,F,.485 if r<2 else .476)
        ix,v=np.unique(v,return_inverse=True)
        ii,jj=np.triu_indices(len(changed),1)
        vu=np.einsum('ij,ij->i',changed[ii],changed[jj])>.43
        target=2e-6 if r%4!=3 else 1.5e-5
        opt=minimize(active,np.ascontiguousarray(changed.ravel()),
            args=(np.r_[Y,STOCK[literal]],u,v,0,ii[vu],jj[vu],F[ix],target,2e-6 if r<3 else 3e-7,-50.),
            jac=True,method='L-BFGS-B',options=dict(maxiter=a.iters,gtol=5e-9,ftol=2e-16,maxcor=14))
        changed=unit(opt.x.reshape(-1,27));u,v,d=scan(changed,F,.4999)
        peer=(changed@changed.T)[ii,jj].max(initial=-1.)
        worst=max(peer,d.max(initial=-1.))
        results.append(worst)
        if worst<best:
            best=worst
            np.savez_compressed(a.output/f'fit{j}.npz',x=changed,release=literal,paid=pay,worst=best,
                                num_add=len(choice),choices=choice,seed=seed)
        if worst<.5-2e-8:break
        use=d>.5000001
        if not use.any():continue
        y,v2=np.unique(v[use],return_inverse=True)
        h=np.bincount(v2,weights=np.maximum(3e-7,d[use]-.5)**1.4)
        n=min(a.expand,len(y));v=k0[y[np.argsort(h)[-n:]]]
        done[v]=True;literal=np.r_[literal,v];changed=np.r_[changed,STOCK[v]]
    return dict(job=j,paid=len(pay),inserted=len(choice),maxdot=best,active=len(changed),history=results)


def main():
    global ARGS,STOCK,DONORS,BASE,IX
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('witness',type=Path);p.add_argument('outside',type=Path)
    p.add_argument('bank',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--jobs',type=int,default=30);p.add_argument('--workers',type=int,default=12)
    p.add_argument('--rounds',type=int,default=12);p.add_argument('--expand',type=int,default=26)
    p.add_argument('--iters',type=int,default=360);p.add_argument('--seed',type=int,default=282911)
    ARGS=p.parse_args();a=ARGS;a.output.mkdir(exist_ok=True,parents=True)
    z=np.load(a.phases);w=np.load(a.witness)
    x=z['base'];L=z['shell'];X=np.r_[x[~np.isin(key(x),key(w['remove']))],w['add']]
    assert len(X)==210108
    STOCK=X/np.sqrt(128.);IX=np.flatnonzero(np.any(X[:,24:]!=0,axis=1));BASE=STOCK[IX]
    h=np.load(a.outside);g=np.load(a.bank)
    b=h['body'];d=h['den'];cost=h['cost'];E=h['edges'];T=h['tn'];
    rng=np.random.default_rng(a.seed)
    rows=np.flatnonzero(cost<=10)
    out=np.c_[b[rows],T[rows]/d[rows,None]]/np.sqrt(128.)
    ce=np.unique(E[rows,1]);ze=np.flatnonzero(~X[:,24:].any(1))
    eq=dict(zip(key(X[ze]).tolist(),ze))
    ec={int(k):eq[key(np.pad(L[k:k+1],((0,0),(0,3)))).tolist()[0]] for k in ce}
    pairs=[]
    for k in ce:
        j=np.flatnonzero(E[rows,1]==k)
        if len(j)<2:continue
        i1,i2=np.where(np.triu(out[j]@out[j].T<.500000001,1))
        for u,v in zip(j[i1],j[i2]):pairs.append((u,v,ec[int(k)],int(cost[rows[u]]+cost[rows[v]])))
    assert len(pairs)
    combos=np.array(pairs,dtype='i4')
    dg=np.diff(g['ip']);lo=np.flatnonzero((dg<=7)&(g['den']==1))
    Bs=g['body'][lo];known=np.isin(np.ascontiguousarray(Bs).view('V24').ravel(),np.ascontiguousarray(X[IX,:24],dtype='i1').view('V24').ravel())
    lo=lo[~known];assert len(lo)
    U=np.c_[g['body'][lo],g['tn'][lo]]/np.sqrt(128.);DONORS=np.r_[out,U]
    # Rank by the union of the literal blockers, not by projection degree.
    u,v,dots=scan(DONORS,BASE,.50000001);ct=np.bincount(u,minlength=len(DONORS))
    off=np.r_[0,np.cumsum(ct)]
    assert np.all(u[1:]>=u[:-1])
    toll=np.array([len(np.union1d(v[off[u]:off[u+1]],v[off[w]:off[w+1]])) for u,w in combos[:,:2]])
    r=np.lexsort((rng.random(len(toll)),toll));rank=np.lexsort((rng.random(len(U)),ct[len(out):]))
    jobs=[]
    for i in range(a.jobs):
        if i%4==0:
            j=int(rank[(i//4)%len(rank)])+len(out);pick=np.array([j]);paid=np.empty(0,'i4')
        else:
            j=r[(i if i<12 else rng.integers(min(len(r),120)))%len(r)]
            pick=combos[j,:2];paid=combos[j,2:3]
        jobs.append((i,pick,paid,a.seed+i))
    print(json.dumps(dict(jobs=len(jobs),external_pairs=len(combos),minimum_overlap_price=int(toll.min()),new_internal=len(U))),flush=True)
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for result in pool.map(fit,jobs):print(json.dumps(result),flush=True)


if __name__=='__main__':main()
