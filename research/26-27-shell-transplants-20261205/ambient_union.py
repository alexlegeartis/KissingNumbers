"""Recombine certified (or stock-checked) normalized rays under integral-stock symmetries."""
import argparse
from math import isqrt
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model


def keys(x):
    return np.ascontiguousarray(x,dtype='i8').view(f'V{x.shape[1]*8}').ravel()


def primitive(x):
    return x//np.gcd.reduce(np.abs(x),axis=1)[:,None]


def audit_fixed(new,fixed):
    # All fixed rows are integer stock rows, of norm squared 128.
    assert 26*int(abs(new).max())*int(abs(fixed).max()) < 2**63
    lim=[isqrt(32*sum(int(w)**2 for w in y)) for y in new]
    keep=np.ones(len(new),bool)
    for i in range(0,len(new),64):
        slab=slice(i,i+64)
        keep[slab]=np.all(new[slab]@fixed.T<=np.asarray(lim[slab])[:,None],axis=1)
    return keep


def solve(a):
    t=np.load(a.stock)
    n=len(t['integer'])
    stock=np.r_[t['integer'],t['frac']].astype('i8')
    sym=np.load(a.sym)
    lookup={k.tobytes(): i for i,k in enumerate(keys(stock[:n]))}
    parts=[]; drop=np.arange(n,len(stock)).tolist()
    pp=[]
    actions=[(p,s) for p,s in zip(sym['perm'],sym['sign'])][:a.limit]
    if a.reverse_body:
        actions += [(p,s*np.r_[[-1]*24,[1]*2]) for p,s in actions]
    target=keys(stock[:n])
    images=[]
    for p,s in actions:
        if a.reverse_body:
            t=stock[:n,p]*s
            _,hit,known=np.intersect1d(target,keys(t),assume_unique=True,return_indices=True)
            take=np.ones(n,bool);take[known]=False
            omit=np.ones(n,bool);omit[hit]=False
            drop.extend(np.flatnonzero(omit))
            index=np.full(n,-1,dtype='i4');index[known]=hit
            images.append((p,s,t,index,take))
        else:
            images.append((p,s,None,None,None))
    for f in a.patch:
        z=np.load(f); idx=z['remove']; y=z['integer_rays']
        pp.append((idx,y))
    for idx, y in pp:
        for p,s,t,index,new_integer in images:
            yy=y[:,p]*s
            ix=idx[idx<n]
            if t is not None:
                rows=index[ix]
                drop.extend(rows[rows>=0])
                include=new_integer.copy()
                include[ix]=False
                parts.append(t[include])
            else:
                zz=stock[ix][:,p]*s
                drop.extend(lookup[j.tobytes()] for j in keys(zz))
            parts.append(yy)
    r=np.unique(drop)
    Yin=np.unique(primitive(np.concatenate(parts+[stock[r]])),axis=0)
    fixed=np.delete(stock,r,axis=0)
    X=Yin[audit_fixed(Yin,fixed)]
    print('owners',len(r),'pool',len(Yin),'admitted',len(X),flush=True)
    F=X/np.linalg.norm(X.astype('f8'),axis=1,keepdims=True)
    B=np.ascontiguousarray(F.T)
    N=[sum(int(x)**2 for x in v) for v in X]
    model=cp_model.CpModel()
    b=[model.NewBoolVar('') for _ in X]
    from fractions import Fraction
    cut=Fraction(1,2)+Fraction(str(a.slack))
    edge=float(cut)
    ne=0
    for start in range(0,len(X),128):
        end=min(start+128,len(X))
        dot=(F[start:end]@ B[:,start:])
        conflict=np.triu(dot>edge+1e-12,1)
        p,q=np.nonzero(np.triu(abs(dot-edge)<1.001e-12,1))
        for i,j in zip(p,q):
            v=X[start+i];w=X[start+j]
            z=sum(int(g)*int(h) for g,h in zip(v,w))
            conflict[i,j]=z>0 and cut.denominator**2*z*z>cut.numerator**2*N[start+i]*N[start+j]
        for j,row in enumerate(conflict):
            ix=np.flatnonzero(row)+start
            if len(ix):
                model.AddBoolAnd([b[k].Not() for k in ix]).OnlyEnforceIf(b[start+j])
                ne+=len(ix)
    print('edges',ne,flush=True)
    score=sum(b)
    model.Add(score>=len(r)+a.gain)
    model.Maximize(score)
    # Seed with the last already certified patch.
    r0,y0=pp[-1]
    direct=np.r_[stock[np.setdiff1d(r,r0)],y0]
    selected=set(keys(primitive(direct)).tolist())
    for i,k in enumerate(keys(X).tolist()):
        model.AddHint(b[i],k in selected)
    s=cp_model.CpSolver()
    s.parameters.max_time_in_seconds=a.seconds
    s.parameters.num_search_workers=a.workers
    status=s.Solve(model)
    print(s.StatusName(status),s.ObjectiveValue(),s.BestObjectiveBound(),flush=True)
    if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        y=X[np.flatnonzero([s.BooleanValue(v) for v in b])]
        _,i,j=np.intersect1d(keys(y),keys(primitive(stock[r])),assume_unique=True,return_indices=True)
        y=np.delete(y,i,axis=0);r=np.delete(r,j)
        assert len(y)-len(r)>=a.gain
        np.savez_compressed(a.output,remove=r,integer_rays=y)
        print('result',len(stock)+len(y)-len(r),len(y),len(r),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock',type=Path)
    p.add_argument('sym',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('patch',nargs='+',type=Path)
    p.add_argument('--limit',type=int,default=16)
    p.add_argument('--reverse-body',action='store_true')
    p.add_argument('--gain',type=int,default=3)
    p.add_argument('--slack',type=float,default=0.,help='experimental angular slack; any output must be exactly rechecked')
    p.add_argument('--workers',type=int,default=8)
    p.add_argument('--seconds',type=int,default=300)
    solve(p.parse_args())
