"""Mix Hadamard-reflected four-coordinate tail flats, then close against antipodes."""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np

from common import base, keys, points, save
from recombine import choose


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=range(28,32));p.add_argument('output',type=Path)
    p.add_argument('--cert29',type=Path);p.add_argument('--start',type=Path)
    p.add_argument('--seed',type=int,default=17391);p.add_argument('--steps',type=int,default=48)
    p.add_argument('--max-exclusive',type=int,default=84000)
    a=p.parse_args();d=a.dimension; w=a.output;w.mkdir(parents=True,exist_ok=True)
    x=points(a.start) if a.start else base(d,cert29=a.cert29)[0]; original=x.copy()
    rng=np.random.default_rng(a.seed)
    flats=list(itertools.combinations(range(24,d),4)); signs=list(itertools.product((-1,1),repeat=3))
    menu=list(itertools.product(flats,signs)); rng.shuffle(menu)
    for i in range(a.steps):
        u,sd=menu[i%len(menu)];u=list(u);v=np.array([1,*sd],dtype='i2')
        source=x if i%4 or len(original)!=len(x) else original
        dot=source[:,u]@v
        if np.any(dot%2):continue
        y=source.copy();y[:,u]-=dot[:,None]//2*v
        if i%5==1:
            y[:,24:]=y[:,24+rng.permutation(d-24)]
        if i%7==2:
            y[:,24:]*=rng.choice(np.array([-1,1],dtype='i2'),d-24)
        n=len(y)-len(np.intersect1d(keys(x),keys(y),assume_unique=True))
        if n>a.max_exclusive:
            print(json.dumps({'test':i,'excluded_by_cutoff':n}),flush=True);continue
        q,r=choose(x,y,rng,32+int(rng.integers(224)))
        print(json.dumps({**r,'test':i,'kind':'four-tail-reflection','flat':u,'sign':v.tolist(),'size':len(q)}),flush=True)
        if r['exchange'] or r['gain']:
            z,t=choose(q,-q,rng,0)
            if t['gain']:
                print(json.dumps({**t,'test':i,'kind':'antipodal','size':len(z)}),flush=True)
            if len(z)>len(x):save(w/f'triality{d}_{len(z)}.npz',z)
            x=z;save(w/f'triality_neutral{d}.npz',x)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
