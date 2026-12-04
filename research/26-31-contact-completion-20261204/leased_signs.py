"""Rebuild all free signs while releasing one or two chosen antipodal guard lines."""

import argparse
import collections
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from ortools.sat.python import cp_model

from common import base, keys, points
from free_signs import export, pool, primitive, projectivity, signs


def solve(y,old,time):
    p=y[:,:-1].astype('f');q=y[:,-1].astype('i4');N=len(y); E=[]
    for i in range(0,N,256):
        g=p[i:i+256]@p.T>64*q[i:i+256,None]*q
        h,j=np.where(g);keep=h+i<j;E.append(np.c_[h[keep]+i,j[keep]])
    ed=np.concatenate(E)
    G=csr_matrix((np.ones(len(ed),'i1'),(ed[:,0],ed[:,1])),shape=(N,N))
    n,lab=connected_components(G,directed=False); out=np.isin(keys(y),keys(old)); slow=0
    for k in range(n):
        ix=np.flatnonzero(lab==k);cur=int(out[ix].sum())
        if len(ix)==1:out[ix]=True;continue
        sg=G[ix,:][:,ix].tocoo();m=cp_model.CpModel();v=[m.new_bool_var(str(i)) for i in range(len(ix))]
        for i,j in zip(sg.row,sg.col):m.add_at_most_one(v[i],v[j])
        # For discovery, witnesses with a feasible better objective suffice.
        if cur:m.add(sum(v)>=cur)
        m.maximize(sum(v))
        for i,j in enumerate(ix):m.add_hint(v[i],int(out[j]))
        s=cp_model.CpSolver();s.parameters.max_time_in_seconds=time;s.parameters.num_search_workers=1
        status=s.solve(m);slow+=status!=cp_model.OPTIMAL
        if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):out[ix]=[s.value(r) for r in v]
    return y[out],slow


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=range(26,32));p.add_argument('output',type=Path)
    p.add_argument('--cert26',type=Path);p.add_argument('--cert29',type=Path);p.add_argument('--start',type=Path)
    p.add_argument('--extra',nargs='*',type=Path,default=[]);p.add_argument('--windows',type=int,default=80)
    p.add_argument('--seed',type=int,default=937550)
    a=p.parse_args();d=a.dimension;rng=np.random.default_rng(a.seed)
    x,f,den=base(d,a.cert26,a.cert29)
    if a.start:
        x=points(a.start)
        with np.load(a.start,allow_pickle=False) as g:
            if 'fraction_numerators' in g:f,den=g['fraction_numerators'],g['fraction_denominators']
    z=primitive(np.r_[np.c_[x,np.ones(len(x),dtype='i2')],np.c_[f,den]])
    old=np.isin(keys(z),keys(signs(z)));paired=np.unique(projectivity(z[old]),axis=0);u=z[~old]
    ext=[]
    for path in a.extra:
        with np.load(path,allow_pickle=False) as q:
            px=q['points'];qual=~q['radicals'].any(1) if 'radicals'in q else np.ones(len(px),dtype=bool)
            den0=q['dens'] if 'dens' in q else np.ones(len(px),'i2')
            ext.append(np.c_[px[qual],den0[qual]])
    donors=pool(u,d,rng,ext,224)
    donors=donors[~np.isin(keys(donors),keys(paired))]
    ax=paired[:,:-1].astype('f').T; den0=paired[:,-1].astype('i4'); cand=[]; fees=[]
    for j in range(0,len(donors),576):
        v=donors[j:j+576]; active=np.arange(len(v)); n=np.zeros(len(v),dtype='i4'); blocker=[[] for p in v]
        for off in range(0,len(paired),4096):
            if not len(active):break
            M=np.abs(v[active,:-1].astype('f')@ax[:,off:off+4096])>64*v[active,-1,None].astype('i4')*den0[off:off+4096]
            n[active]+=M.sum(1); ok=n[active]<=2
            for i,buf in zip(active[ok],M[ok]): blocker[i].extend(off+np.flatnonzero(buf))
            active=active[ok]
        for i in active:
            cand.append(v[i]);fees.append(tuple(blocker[i]))
    donor=np.array(cand,dtype='i2'); groups=collections.defaultdict(list)
    for i,k in enumerate(fees):groups[k].append(i)
    fixed=donor[groups[()]]; pairs=[k for k in groups if len(k)==2]; singles=[k for k in groups if len(k)==1]
    print('candidate directions',len(donors),'selected',collections.Counter(map(len,fees)),'single fee classes',len(singles),'double fee classes',len(pairs),flush=True)
    def weight(q):
        return len(groups[q])+sum(len(groups[(i,)]) for i in q)
    order=sorted(singles,key=weight,reverse=True)[:a.windows//2]+sorted(pairs,key=weight,reverse=True)[:a.windows//2]
    best=len(z); slow=0
    for i,win in enumerate(order):
        temp=np.r_[fixed,paired[list(win)],donor[groups[win]]]
        if len(win)>1:
            temp=np.concatenate([temp]+[donor[groups[(j,)]] for j in win])
        menu=np.unique(np.r_[temp,signs(temp)],axis=0)
        hard=np.ones(len(paired),dtype=bool);hard[list(win)]=False
        v=paired[list(win)]
        chosen,unknown=solve(menu,np.r_[u,v,signs(v)],.55 if i%4 else 1.8);slow+=bool(unknown)
        child=np.r_[paired[hard],signs(paired[hard]),chosen]
        if len(child)>best:
            best=len(child); export(a.output,child);print('WIN',d,i,best,'leased',list(win),flush=True)
        if i%20==0:print('worked',i+1,'best',best,'unresolved windows',slow,flush=True)
    print('final',best,'initial',len(z),'windows',len(order),'unresolved',slow,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
