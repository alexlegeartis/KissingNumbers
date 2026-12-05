"""Probe the full incumbent polar and recover zero-margin rational vertices."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
from math import lcm
import multiprocessing as mp
from pathlib import Path
import numpy as np
from scipy.linalg import qr
import polar


def solve_q(C):
    n=len(C);M=[[Fraction(int(v)) for v in x]+[Fraction(64)] for x in C]
    for j in range(n):
        k=next((k for k in range(j,n) if M[k][j]),None)
        if k is None:return None
        M[j],M[k]=M[k],M[j];u=M[j][j];M[j]=[v/u for v in M[j]]
        for i in range(n):
            if i==j:continue
            t=M[i][j]
            if t:M[i]=[p-t*q for p,q in zip(M[i],M[j])]
    z=[M[i][-1] for i in range(n)];den=lcm(*(q.denominator for q in z));v=[int(den*q) for q in z]
    if max(map(abs,v))>=1000000000:return None
    return np.array(v,dtype='i8')


def run(z):
    k,tag,v=z;rng=np.random.default_rng(A.seed+k*1591);v=polar.unit(v.astype('f8'))
    sc,x,calls=polar.extrema(v,v,KEPT,OTHERS,rng,A);nop='no feasible vertex';answer=None
    if x is not None:
        nop='inside'
        if sc>=.9999995:
            raw=x*sc*np.sqrt(128.);u,d=polar.dots(x*sc);active=u[d>.4999995]
            choices=[np.rint(x*100000000).astype('i8'),np.rint(raw).astype('i8')]
            if len(active)>=27:
                _,R,P=qr(F[active].astype('f8').T,mode='economic',pivoting=True)
                if np.min(abs(R.diagonal()))>1.e-6:
                    a0=solve_q(F[active[P[:27]]]);
                    if a0 is not None:choices.append(a0)
            for f in choices:
                if f.any() and polar.integer_ok(f,F,[]):
                    answer=f;nop='exact insertion';break
    return dict(job=k,tag=tag,norm=float(sc),calls=calls,state=nop),answer


def main():
    global A,F,KEPT,OTHERS
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('spare',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--alternate',type=Path);p.add_argument('--trials',type=int,default=300);p.add_argument('--workers',type=int,default=20)
    p.add_argument('--ascent',type=int,default=4);p.add_argument('--cuts',type=int,default=65);p.add_argument('--radius',type=float,default=1.35)
    p.add_argument('--seed',type=int,default=23945);A=p.parse_args();q=np.load(A.stock)
    F=np.load(A.alternate)['coordinates'] if A.alternate else q['base'];polar.X=F.astype('f8')/np.sqrt(128.);polar.T=np.ascontiguousarray(polar.X.astype('f'))
    KEPT=np.ones(len(F),bool);OTHERS=np.empty((0,27));rng=np.random.default_rng(A.seed)
    H=np.load(A.spare);cand=H['candidate'];price=H['cost'];tail=(F[:,24:].astype('i4')**2).sum(1)
    focus=np.flatnonzero((price>=2)&(price<=10));offset=np.flatnonzero(tail>0);plan=[]
    for k in range(A.trials):
        if k%4==0:
            x=cand[rng.choice(focus)].astype(float);tag='spare'
        elif k%4==1:
            t=F[rng.choice(offset)].astype(float);u=np.flatnonzero(F.astype('f')@t.astype('f')==64)
            x=t-F[rng.choice(u)].astype(float)*.21;tag='contact_corner'
        elif k%4==2:
            t,u=F[rng.choice(offset,2,replace=False)].astype(float);x=t+.40*u;tag='lift_blend'
        else:
            x=rng.standard_normal(27);tag='random'
        plan.append((k,tag,x))
    print(json.dumps(dict(trials=len(plan),stock=len(F))),flush=True)
    with mp.get_context('fork').Pool(A.workers) as pool:
        for r,q in pool.imap_unordered(run,plan,chunksize=1):
            print(json.dumps(r),flush=True)
            if q is not None:
                np.savez_compressed(A.output,rays=q[None,:],alternate=bool(A.alternate));pool.terminate();break


if __name__=='__main__':main()
