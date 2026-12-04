"""Optimize both signs on mixed donor directions that clear the paired exterior."""

import argparse
import collections
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from ortools.sat.python import cp_model

from common import base, keys, points, save, ROOT
sys.path.insert(0,str(ROOT/'common'))
from golay import golay24


def primitive(z):
    g=np.gcd.reduce(np.abs(z),axis=1)
    return (z//g[:,None]).astype('i2')


def signs(z):
    z=z.copy(); z[:,:-1]*=-1;return z


def projectivity(z):
    m=np.argmax(z[:,:-1]!=0,axis=1);k=np.where(z[np.arange(len(z)),m]<0,-1,1)
    q=z.copy();q[:,:-1]*=k[:,None];return q


def export(path,z):
    ok=z[:,-1]==1;save(path,z[ok,:-1],z[~ok,:-1],z[~ok,-1])


def pool(u,d,rng,extra,transforms):
    chunks=[u]; code=golay24(); code=code[code.sum(1)==8]
    for i in range(transforms):
        y=u.copy(); tail=rng.permutation(d-24); y[:,24:d]=u[:,24+tail]*rng.choice(np.array([-1,1],dtype='i2'),d-24)
        if i%7==2:y[:,:24]*=1-2*code[rng.integers(len(code))].astype('i2')
        if d>=28 and i%2==0:
            h=rng.choice(np.arange(24,d),4,replace=False);v=rng.choice(np.array([-1,1],dtype='i2'),4)
            delta=y[:,h]@v
            if np.all(delta%2==0):y[:,h]-=delta[:,None]//2*v
        chunks.append(y)
    if extra:chunks.extend(extra)
    buf=primitive(np.concatenate(chunks)); return np.unique(projectivity(buf),axis=0)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=range(26,32));p.add_argument('output',type=Path)
    p.add_argument('--cert26',type=Path);p.add_argument('--cert29',type=Path);p.add_argument('--start',type=Path)
    p.add_argument('--extra',nargs='*',type=Path,default=[]);p.add_argument('--transforms',type=int,default=128)
    p.add_argument('--seed',type=int,default=93826);p.add_argument('--seconds',type=int,default=25)
    a=p.parse_args();d=a.dimension;rng=np.random.default_rng(a.seed)
    x,f,den=base(d,a.cert26,a.cert29)
    if a.start:
        x=points(a.start)
        with np.load(a.start,allow_pickle=False) as g:
            if 'fraction_numerators' in g:f,den=g['fraction_numerators'],g['fraction_denominators']
    z=primitive(np.r_[np.c_[x,np.ones(len(x),dtype='i2')],np.c_[f,den]])
    r=np.isin(keys(z),keys(signs(z)));paired=np.unique(projectivity(z[r]),axis=0);u=z[~r]
    ext=[]
    for path in a.extra:
        with np.load(path,allow_pickle=False) as data:
            w=data['points']; den0=data['dens'] if 'dens' in data else np.ones(len(w),dtype='i2')
            good=np.ones(len(w),dtype=bool)
            if 'radicals' in data:good&=~data['radicals'].any(1)
            ext.append(np.c_[w[good],den0[good]])
    donors=pool(u,d,rng,ext,a.transforms)
    donors=donors[~np.isin(keys(donors),keys(paired))]
    print(d,'paired lines',len(paired),'unpaired rows',len(u),'distinct proposed lines',len(donors),flush=True)
    f0=paired[:,:-1].astype('f').T; pa=paired[:,-1].astype('i4')
    avail=[]
    for j in range(0,len(donors),576):
        v=donors[j:j+576];active=np.arange(len(v))
        # Each geometric decline is exact integer binary32. All denominators
        # are at most 159, and the dot magnitude is at most 128*159**2.
        for off in range(0,len(paired),4096):
            if not len(active):break
            M=np.abs(v[active,:-1].astype('f')@f0[:,off:off+4096]);q=v[active,-1:].astype('i4');good=(M<=64*q*pa[off:off+4096]).all(1)
            active=active[good]
        if len(active):avail.append(v[active])
    if avail: y=np.concatenate(avail)
    else:y=np.zeros((0,d+1),dtype='i2')
    a0=np.r_[y,signs(y)]; assert np.isin(keys(u),keys(a0)).all()
    integer=a0[:,:-1].astype('f'); den0=a0[:,-1].astype('i4')
    pairs=[]; D=len(a0)
    for i in range(0,D,256):
        z0=integer[i:i+256]@integer.T>64*den0[i:i+256,None]*den0
        h,k=np.where(z0);ok=h+i<k
        pairs.append(np.c_[h[ok]+i,k[ok]])
    edge=np.concatenate(pairs) if pairs else np.empty((0,2),dtype='i4')
    adj=csr_matrix((np.ones(len(edge),'i1'),(edge[:,0],edge[:,1])),shape=(D,D)); nc, lab=connected_components(adj,directed=False)
    chosen=np.isin(keys(a0),keys(u)); exact=collections.Counter();
    print('admitted lines',len(y),'conflicts',len(edge),'components',nc,'largest',np.bincount(lab).max(initial=0),flush=True)
    for k in range(nc):
        q=np.flatnonzero(lab==k); old=chosen[q].sum()
        if len(q)==1:chosen[q]=True;continue
        Z=adj[q,:][:,q].tocoo();model=cp_model.CpModel();v=[model.new_bool_var(str(i)) for i in q]
        for i,j in zip(Z.row,Z.col): model.add_at_most_one(v[i],v[j])
        if old: model.add(sum(v)>=old)
        model.maximize(sum(v))
        for j,t in enumerate(q):model.add_hint(v[j],int(chosen[t]))
        solver=cp_model.CpSolver();solver.parameters.max_time_in_seconds=a.seconds
        solver.parameters.num_search_workers=1
        status=solver.solve(model);exact[solver.status_name(status)]+=1
        if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
            s=np.array([solver.value(w) for w in v],dtype=bool)
            if s.sum()>=old:chosen[q]=s
    best=np.r_[z[r],a0[chosen]]
    print('finished',d,'status',dict(exact),'gain',len(best)-len(z),'final',len(best),flush=True)
    export(a.output,best)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
