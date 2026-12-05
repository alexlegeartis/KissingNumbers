"""Search full-dimensional paid pockets by lazy polar-vertex exploration."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path
import numpy as np
from scipy.optimize import linprog


def unit(x):return x/np.linalg.norm(x)


def dots(y):
    approx=T@np.asarray(y,dtype='f')
    sel=np.flatnonzero(approx>.425)
    return sel,X[sel]@y


def integer_ok(q,fixed,other):
    r=q.astype('i8');nr=sum(int(v)*int(v) for v in r)
    x=np.asarray(fixed,dtype='i4');v=(x.astype('f8')@r)/np.sqrt(128.*nr)
    if v.max(initial=-1.)>.500000000001:return False
    u=r.tolist()
    for k in np.flatnonzero(abs(v-.5)<=1.00001e-12):
        z=sum(int(a)*int(b) for a,b in zip(u,x[k]));
        if z>0 and 4*z*z>128*nr:return False
    for a0 in other:
        z=sum(int(a)*int(b) for a,b in zip(u,a0));t=sum(int(a)*int(a) for a in a0)
        if z>0 and 4*z*z>nr*t:return False
    return True


def extrema(direction,roi,kept,others,rng,a):
    use0,d=dots(direction);use=kept[use0];use0,d=use0[use],d[use]
    keep=np.zeros(len(X),bool)
    il=np.argsort(d)[-1800:];keep[use0[il]]=True
    # A cube around the source slot prevents unrelated cones from winning
    # just because they contain an original row which was also released.
    b=list(zip(np.maximum(-1,roi-a.radius),np.minimum(1,roi+a.radius)))
    best=-1.;u0=None;calls=0
    for h in range(a.ascent):
        settle=False
        for it in range(13):
            F=np.r_[X[keep],others]
            result=linprog(-direction,A_ub=F,b_ub=np.full(len(F),.5-2e-8),bounds=b,method='highs-ds',
                           options={'time_limit':4.,'threads':1,'primal_feasibility_tolerance':1e-8})
            calls+=1
            if not result.success:break
            x=result.x;u,d=dots(x);mask=kept[u]&~keep[u];u,d=u[mask],d[mask]
            if d.max(initial=-1.)<=.500000001:
                settle=True;break
            k=np.argsort(d)[-a.cuts:];keep[u[k[d[k]>.500000001]]]=True
        if not settle:
            break
        norm=np.linalg.norm(x)
        if norm>best:best=norm;u0=unit(x)
        if norm>1.+2e-7:break
        if h+1<a.ascent:direction=unit(x+rng.normal(0,.012,x.shape))
    return best,u0,calls


def run(job):
    job,seed,root,pay=job;rng=np.random.default_rng(seed);a=CLI
    kept=np.ones(len(X),bool);kept[pay]=False;P=RAW[kept];R=X[pay];v=unit(root.astype(float))
    q=R@v
    order=np.argsort(-q);R=R[order];origin=R.copy()
    hand=[];Y=[];stats=[];calls=0
    # The opening is itself exact, with the original neighbours in pay
    # removed. Some jobs allow it to move via a different polar objective.
    u=root.astype('i8')
    if integer_ok(u,P,[]):hand.append(u.tolist());Y.append(unit(u.astype(float)))
    labs=list(range(len(R)))
    if job%4==0:labs=list(rng.permutation(labs))
    for k in labs:
        b=R[k];t=unit(b-.43*v+rng.normal(0,.025,27));record=[]
        for try0 in range(a.tries):
            t=unit(t+rng.normal(0,.05 if try0==0 else .13,27))
            sc,y,c=extrema(t,b,kept,np.asarray(Y).reshape(-1,27),rng,a);calls+=c;record.append(sc)
            if y is None:continue
            # Try both rational directions and literal small integral rays.
            variants=[np.rint(y*100000000).astype('i8'),np.rint(y*np.sqrt(128.)).astype('i8')]
            for f in variants:
                if f.any() and integer_ok(f,P,hand):hand.append(f.tolist());Y.append(unit(f.astype(float)));break
            else:continue
            break
        stats.append(record)
    gain=len(Y)-len(pay)
    if gain>=0:
        np.savez_compressed(a.output/f'polar{job:03d}.npz',removed=pay,rays=np.asarray(hand,dtype='i8'),scope='pinned',gain=gain,source=LABEL)
    return dict(job=job,paid=len(pay),found=len(Y),gain=gain,best_norm=max(max(r,default=-1) for r in stats),calls=calls)


def main():
    global X,T,CLI,RAW,LABEL
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('spare',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--alternate',type=Path);p.add_argument('--trials',type=int,default=80);p.add_argument('--workers',type=int,default=12)
    p.add_argument('--radius',type=float,default=.43);p.add_argument('--ascent',type=int,default=3);p.add_argument('--tries',type=int,default=3)
    p.add_argument('--cuts',type=int,default=50);p.add_argument('--seed',type=int,default=19535);a=p.parse_args();CLI=a
    a.output.mkdir(exist_ok=True,parents=True)
    RAW=np.load(a.alternate)['coordinates'] if a.alternate else np.load(a.stock)['base'];R=RAW.astype('f8')
    LABEL='alternate96' if a.alternate else 'incumbent';X=R/np.sqrt(128.);T=np.ascontiguousarray(X.astype('f'))
    D=np.load(a.spare)['candidate'];H=np.flatnonzero(((RAW[:,24:].astype('i4')**2).sum(1)==64))
    g=D.astype('f')@RAW[H].astype('f').T;price=(g>64).sum(1)
    # Reprice against every stock row after the head-only preselection.
    f=np.flatnonzero((price>=2)&(price<=5));rng=np.random.default_rng(a.seed);f=rng.permutation(f)
    plan=[];seen=set()
    for i in f:
        u=np.flatnonzero(RAW.astype('f')@D[i].astype('f')>64)
        if len(u)<2 or len(u)>5:continue
        k=tuple(u.tolist())
        if k in seen:continue
        seen.add(k);plan.append((len(plan),a.seed+len(plan)*803,D[i],u))
        if len(plan)>=a.trials:break
    print(json.dumps(dict(trials=len(plan),baseline=LABEL,distinct_openings=len(seen))),flush=True)
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as E:
        for r in E.map(run,plan):print(json.dumps(r),flush=True)


if __name__=='__main__':main()
