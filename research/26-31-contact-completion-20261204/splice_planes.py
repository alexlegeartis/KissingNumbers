"""Import cheap points from rotations mixing Leech and tail coordinates."""

import argparse
import collections
from pathlib import Path

import numpy as np

from common import base, keys, points


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=(26,27,28));p.add_argument('output',type=Path)
    p.add_argument('--cert26',type=Path);p.add_argument('--start',type=Path)
    p.add_argument('--seed',type=int,default=128302);p.add_argument('--angles',type=int,default=12);p.add_argument('--cap',type=int,default=6)
    a=p.parse_args();d=a.dimension;rng=np.random.default_rng(a.seed)
    x,f,den=base(d,a.cert26)
    if a.start:
        x=points(a.start)
        with np.load(a.start,allow_pickle=False) as g:
            if 'fraction_numerators' in g:f,den=g['fraction_numerators'],g['fraction_denominators']
    X=np.r_[np.c_[x,np.ones(len(x),dtype='i2')],np.c_[f,den]].astype('i8')
    X//=np.gcd.reduce(np.abs(X),axis=1)[:,None]
    K=keys(X); all0={}; kind=collections.Counter(); cap=a.cap
    for i in range(a.angles):
        Y=X.copy();body=rng.choice(24,2,replace=False);tail=24+rng.choice(d-24,2,replace=False)
        if i%2:
            h=np.r_[body,tail];v=rng.choice(np.array([-1,1],dtype='i8'),4);dot=Y[:,h]@v
            Y*=2;Y[:,h]-=dot[:,None]*v
        else:
            h=[body[0],tail[0]];Y[:,h]=Y[:,h[::-1]]
        Y//=np.gcd.reduce(np.abs(Y),axis=1)[:,None]
        _,l,r=np.intersect1d(K,keys(Y),assume_unique=True,return_indices=True)
        old=np.ones(len(X),dtype=bool);new=np.ones(len(Y),dtype=bool);old[l]=False;new[r]=False
        ix=rng.permutation(np.flatnonzero(old));V=Y[new];af=X[ix,:-1].astype('f').T;md=X[ix,-1]
        counts=collections.Counter()
        for start in range(0,len(V),320):
            v=V[start:start+320];action=np.arange(len(v));toll=np.zeros(len(v),dtype='i4');fees=[[] for _ in v]
            for k in range(0,len(ix),4096):
                if not len(action):break
                dots=v[action,:-1].astype('f')@af[:,k:k+4096]
                bad=dots>64*v[action,-1,None]*md[k:k+4096]
                toll[action]+=bad.sum(1); check=toll[action]<=cap
                for j,q in zip(action[check],bad[check]):fees[j].extend(ix[k+np.flatnonzero(q)].tolist())
                action=action[check]
            for j in action:
                value=tuple(map(int,v[j])); all0[value]=sorted(fees[j]);counts[int(toll[j])]+=1
        kind.update(counts)
        print('angle',i,'axes',h,'image exclusive',len(V),'prices',dict(sorted(counts.items())),flush=True)
        if all0:
            rows=np.array(list(all0),dtype='i2');b=np.array([v+[-1]*(cap-len(v)) for v in all0.values()],dtype='i4')
            np.savez_compressed(a.output,points=rows[:,:-1],dens=rows[:,-1],blockers=b)
    print('distinct viable',len(all0),'accounted price rows',dict(sorted(kind.items())),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
