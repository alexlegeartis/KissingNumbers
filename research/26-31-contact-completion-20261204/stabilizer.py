"""Find octad-stabilizer permutations, then jointly change body and tail charts."""

import argparse
import itertools
import json
from pathlib import Path
import sys

import numpy as np

from common import ROOT, base, keys, points, save
from recombine import choose
sys.path.insert(0,str(ROOT/'common'))
from golay import golay24

OCTAD=(0,2,4,5,6,10,11,23)


def permutations(n,seed):
    rng=np.random.default_rng(seed)
    code=golay24(); mask=1<<np.arange(24); U=(1<<24)-1
    octads=code[code.sum(1)==8]
    allm=octads @ mask
    lookup={sum(1<<int(i) for i in v):int(o) for t,o in zip(octads,allm)
            for v in itertools.combinations(np.flatnonzero(t),5)}
    h=sum(1<<i for i in OCTAD)
    order=(*OCTAD,*(i for i in range(24) if i not in OCTAD)); limits=[]
    for i,c in enumerate(order):
        lim=[]; prefix=sum(1<<j for j in order[:i]);
        for q in map(int,allm):
            v=q&prefix
            if v.bit_count()>=5:
                args=[k for k in order[:i] if (v>>k)&1][:5]
                lim.append((args,bool((q>>c)&1)))
        limits.append(lim)
    pi=np.full(24,-1,dtype='i4')
    def walk(k,used):
        if k==24:return True
        avail=(h if k<8 else U^h) & ~used
        for idx,incl in limits[k]:
            m=lookup[sum(1<<int(pi[j]) for j in idx)]
            avail &= m if incl else U^m
            if not avail:return False
        for j in rng.permutation([j for j in range(24) if (avail>>j)&1]):
            pi[order[k]]=j
            if walk(k+1,used|(1<<int(j))):return True
        return False
    words={tuple(row) for row in octads}; samples=[]
    for j in range(n):
        assert walk(0,0)
        q=pi.copy(); assert len(np.unique(q))==24 and set(q[list(OCTAD)])==set(OCTAD)
        assert {tuple(row) for row in octads[:,q]}==words
        samples.append(q)
    return np.unique(samples,axis=0)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('dimension',type=int,choices=range(27,32));cli.add_argument('output',type=Path)
    cli.add_argument('--cert29',type=Path);cli.add_argument('--start',type=Path);cli.add_argument('--number',type=int,default=32)
    cli.add_argument('--seed',type=int,default=13233);cli.add_argument('--max-exclusive',type=int,default=76000)
    a=cli.parse_args();d=a.dimension;a.output.mkdir(parents=True,exist_ok=True)
    x=points(a.start) if a.start else base(d,cert29=a.cert29)[0]; start=x.copy()
    rng=np.random.default_rng(a.seed)
    for i,p in enumerate(permutations(a.number,a.seed)):
        q=np.arange(d-24) if i%2==0 else rng.permutation(d-24)
        phase=np.ones(d-24,dtype='i2') if i%3==0 else rng.choice(np.array([-1,1],dtype='i2'),d-24)
        old=start if i%3==0 else x
        y=np.c_[old[:,p],old[:,24+q]*phase]
        n=len(y)-len(np.intersect1d(keys(x),keys(y),assume_unique=True))
        if n>a.max_exclusive:
            print(json.dumps({'test':i,'excluded_by_cutoff':n}),flush=True);continue
        z,r=choose(x,y,rng,180 if i%3!=1 else 0)
        print(json.dumps({**r,'test':i,'size':len(z),'body':p.tolist(),'tail':q.tolist(),'phase':phase.tolist()}),flush=True)
        if r['gain']:save(a.output/f'gain{d}_{len(z)}.npz',z)
        if r['exchange']:
            x=z;save(a.output/f'stabilized{d}.npz',x)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
