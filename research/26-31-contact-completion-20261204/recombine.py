"""Match across signed tail permutations, with optional neutral alternating moves."""

from collections import deque
from itertools import combinations
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from common import ROOT, base, keys, save
sys.path.insert(0,str(ROOT/'common'))
from golay import golay24


def choose(a,b,rng,neutral_budget,scaled=False):
    ak,bk=keys(a),keys(b)
    overlap,ia,ib=np.intersect1d(ak,bk,assume_unique=True,return_indices=True)
    oka=np.ones(len(a),dtype=bool); okb=np.ones(len(b),dtype=bool)
    oka[ia]=False; okb[ib]=False
    mapped=np.flatnonzero(oka)
    bx=b[okb]
    mag = 128*int(a[:,-1].max(initial=1))*int(b[:,-1].max(initial=1)) if scaled else 128
    assert mag < 2**53
    precision='f' if mag < 2**24 else 'd'
    ax=a[oka].astype(precision)
    bound = 64*ax[:,-1] if scaled else 64
    if scaled:
        ax=ax[:,:-1].copy()
    if not len(bx):
        return a, {'exclusive':0,'gain':0,'exchange':0}
    ip=np.empty(len(bx)+1,dtype='i4'); ip[0]=0; ix=[]
    for i in range(0,len(bx),256):
        block=bx[i:i+256].astype(precision)
        dot= (block[:,:-1] if scaled else block) @ ax.T
        j,k=np.where(dot>(block[:,-1,None]*bound if scaled else bound))
        ip[i+1:i+len(dot)+1]=ip[i]+np.cumsum(np.bincount(j,minlength=len(dot)))
        ix.append(k.astype('i4'))
    graph=csr_matrix((np.ones(int(ip[-1]),dtype='i1'),np.concatenate(ix),ip),shape=(len(bx),len(ax)))
    matched=maximum_bipartite_matching(graph,perm_type='column')
    reverse=np.full(len(ax),-1,dtype='i4'); hit=matched>=0; reverse[matched[hit]]=np.flatnonzero(hit)
    # Matching links imply that choosing a new row forces the matched new
    # rows of all old neighbours. Reaching an unmatched old row loses a point.
    links=reverse[graph.indices]
    def closure(seeds,marked,limit=None):
        selected=set(map(int,seeds)); todo=list(selected)
        while todo:
            j=todo.pop()
            for k in links[ip[j]:ip[j+1]]:
                if k<0:
                    return None
                if k not in selected and not marked[k]:
                    selected.add(int(k)); todo.append(int(k))
                    if limit is not None and len(selected)>limit:
                        return None
        return selected
    mark=np.zeros(len(bx),dtype=bool)
    seed=np.flatnonzero(~hit)
    if len(seed):
        cl=closure(seed,mark); assert cl is not None
        mark[list(cl)]=True
    if neutral_budget:
        deg=np.diff(ip)
        ids=np.flatnonzero(((deg<=5) if neutral_budget<2048 else np.ones(len(deg),dtype=bool))&~mark)
        saved=0
        for i in rng.permutation(ids)[:240]:
            if mark[i]:continue
            cl=closure([i],mark,neutral_budget-saved)
            if cl:
                mark[list(cl)]=True; saved+=len(cl)
                if saved>=neutral_budget:break
    if not mark.any():
        return a, {'exclusive':len(bx),'edges':graph.nnz,'gain':len(seed),'exchange':0}
    omit=np.unique(np.concatenate([graph.indices[ip[i]:ip[i+1]] for i in np.flatnonzero(mark)]))
    keep=np.ones(len(a),dtype=bool); keep[mapped[omit]]=False
    x=np.r_[a[keep],bx[mark]]
    assert len(x)==len(a)+len(seed)
    return x, {'exclusive':len(bx),'edges':graph.nnz,'gain':len(seed),'exchange':int(mark.sum())}


def menu(d,rng,random):
    dim=d-24
    seq=[]
    for i,j in combinations(range(dim),2):
        v=np.arange(dim);v[i],v[j]=v[j],v[i];seq.append((v,np.ones(dim,dtype='i2'),None))
    for j in range(dim):
        s=np.ones(dim,dtype='i2');s[j]=-1;seq.append((np.arange(dim),s,None))
    for i,j in combinations(range(dim),2):
        s=np.ones(dim,dtype='i2');s[[i,j]]=-1;seq.append((np.arange(dim),s,None))
    c=golay24();c=c[(c.sum(1)==8)|(c.sum(1)==12)]
    for j in range(random):
        b=None if j%3!=0 else (1-2*c[rng.integers(len(c))].astype('i2'))
        seq.append((rng.permutation(dim),rng.choice(np.array([-1,1],dtype='i2'),dim),b))
    return seq


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=range(27,32));p.add_argument('directory',type=Path)
    p.add_argument('--cert29',type=Path);p.add_argument('--seed',type=int,default=17391)
    p.add_argument('--random',type=int,default=32);p.add_argument('--start',type=Path)
    p.add_argument('--max-exclusive',type=int,default=62000)
    a=p.parse_args();d=a.dimension; w=a.directory;w.mkdir(parents=True,exist_ok=True)
    x,_,_=base(d,cert29=a.cert29)
    if a.start:
        from common import points
        x=points(a.start)
    start=x.copy();rng=np.random.default_rng(a.seed)
    for i,(p,s,b) in enumerate(menu(d,rng,a.random)):
        # Alternate transforming the original and the evolving packing.
        z=x if i%4 else start
        y=z.copy();y[:,24:]=z[:,24+p]*s
        if b is not None:y[:,:24]*=b
        n=len(y)-len(np.intersect1d(keys(x),keys(y),assume_unique=True))
        if n>a.max_exclusive:
            print(json.dumps({'test':i,'excluded_by_cutoff':n}),flush=True);continue
        q,r=choose(x,y,rng,96 if i%3!=1 else 0)
        r.update(test=i,size=len(q),tail=p.tolist(),sign=s.tolist(),body=b.tolist() if b is not None else None)
        print(json.dumps(r),flush=True)
        if r['gain']:
            save(w/f'union{d}_{len(q)}.npz',q)
        if r['exchange']:
            x=q
            save(w/f'neutral{d}.npz',x)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
