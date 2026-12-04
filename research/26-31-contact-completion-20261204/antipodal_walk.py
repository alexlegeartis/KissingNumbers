"""Alternate neutral recombinations and exact antipode completion."""

import argparse
import json
from pathlib import Path

import numpy as np

from common import base, keys, ROOT, points, save
from recombine import choose, menu


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=range(26,32));p.add_argument('output',type=Path)
    p.add_argument('--cert26',type=Path);p.add_argument('--cert29',type=Path);p.add_argument('--start',type=Path)
    p.add_argument('--seed',type=int,default=17391);p.add_argument('--random',type=int,default=28)
    p.add_argument('--neutral-budget',type=int,default=256)
    p.add_argument('--max-exclusive',type=int,default=57000);p.add_argument('--passes',type=int,default=1)
    a=p.parse_args();d=a.dimension; w=a.output;w.mkdir(parents=True,exist_ok=True)
    x, f, den=base(d,a.cert26,a.cert29)
    if a.start:
        x=points(a.start)
        with np.load(a.start,allow_pickle=False) as g:
            if 'fraction_numerators' in g:f,den=g['fraction_numerators'],g['fraction_denominators']
            elif 'numerators' in g:f,den=g['numerators'],g['denominators']
    scaled=d==26
    if scaled:
        x=np.r_[np.c_[x,np.ones(len(x),dtype='i2')],np.c_[f,den]]
        x=x//np.gcd.reduce(np.abs(x),axis=1)[:,None]
    s=x.copy(); rng=np.random.default_rng(a.seed)
    def freeze(x,f):
        if scaled:
            masked=x[:,-1]==1;save(f,x[masked,:-1],x[~masked,:-1],x[~masked,-1])
        else:save(f,x)
    def antipodal(z,i,desc):
        y=-z if not scaled else np.c_[-z[:,:-1],z[:,-1]]
        q,r=choose(z,y,rng,0,scaled)
        print(json.dumps({**r,'test':i,'mode':'antipodal','seed_kind':desc,'size':len(q)}),flush=True)
        return q,r['gain']
    x,n=antipodal(x,-1,'starting');
    if n:freeze(x,w/f'walk{d}_{len(x)}.npz')
    for phase in range(a.passes):
        office=menu(d,rng,a.random)
        for i in rng.permutation(len(office)):
            p0,sg,b=office[i]
            z=x if (i%5 or len(s)!=len(x)) else s
            y=z.copy();y[:,24:d]=z[:,24+p0]*sg
            if b is not None:y[:,:24]*=b
            n=len(y)-len(np.intersect1d(keys(x),keys(y),assume_unique=True))
            if n>a.max_exclusive:
                print(json.dumps({'test':int(i),'excluded_by_cutoff':n}),flush=True);continue
            q,r=choose(x,y,rng,32+int(rng.integers(max(1,a.neutral_budget-32))),scaled)
            if not r['exchange'] and not r['gain']:continue
            print(json.dumps({**r,'test':int(i),'mode':'recombine','size':len(q)}),flush=True)
            initial=len(x)
            x,ng=antipodal(q,int(i),'transformed')
            if initial<len(x):freeze(x,w/f'walk{d}_{len(x)}.npz')
            freeze(x,w/f'walk_neutral{d}.npz')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
