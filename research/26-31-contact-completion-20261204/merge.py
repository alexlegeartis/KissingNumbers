"""Merge priced donors and verify their actual blocker geometry for joint search."""

import argparse
import collections
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from common import base, keys, ROOT
sys.path.insert(0,str(ROOT/'common'))
from leech import build


def positive(a,b):
    return ((b==0)&(a>0)|(b>0)&((a>=0)|(2*b*b>a*a))|(b<0)&(a>0)&(a*a>2*b*b))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=range(26,32));p.add_argument('output',type=Path)
    p.add_argument('--cert26',type=Path);p.add_argument('--cert29',type=Path)
    p.add_argument('--corners',type=Path,nargs='*',default=[]);p.add_argument('--earlier',type=Path)
    p.add_argument('--rational',type=Path);p.add_argument('--keep-matched',action='store_true')
    a=p.parse_args();d=a.dimension
    x,F,den=base(d,a.cert26,a.cert29)
    U=np.r_[x,F].astype('i8'); v=np.r_[np.ones(len(x),dtype='i8'),den]
    H,S,D,E,I=[],[],[],[],[]
    def add(h,s,q,e,i):
        H.extend(h); S.extend(s); D.extend(q); E.extend(e); I.extend([i]*len(h))
    for path in a.corners:
        with np.load(path,allow_pickle=False) as z:
            h=z['points']; add(h,z['radicals'] if 'radicals' in z else np.zeros_like(h),
                               z['dens'] if 'dens' in z else np.ones(len(h),dtype='i4'),
                               z['blockers'],5 if path.stem.startswith('splice') else (4 if 'radicals' in z else 1))
    if a.earlier:
        with np.load(a.earlier,allow_pickle=False) as z:
            add(z['nums'],z['radicals'],z['dens'],z['blockers'],2)
    if a.rational:
        assert d==26
        with np.load(a.rational,allow_pickle=False) as z:
            h,q,e=z['p'],z['den'],z['owners']
        L=2*build().astype('i2'); L=L[np.lexsort(L.T[::-1])]; L=np.pad(L,((0,0),(0,2)))
        lut={k.tobytes(): i for i,k in enumerate(keys(x))}
        own=np.array([lut.get(k.tobytes(),-1) for k in keys(L)])
        # These rational candidates were priced against the integer base with
        # the 64 displaced equatorial points returned. Add the actual chamber
        # blockers, but charge only roots present in the complete base.
        for start in range(0,len(h),768):
            c=h[start:start+768].astype('i8'); cq=q[start:start+768]; ce=e[start:start+768]
            fees=(c@F.astype('i8').T)>64*cq[:,None]*den
            ex=np.where(ce>=0,own[ce],-1)
            arr=[np.unique(np.r_[w[w>=0],len(x)+np.flatnonzero(z)]) for w,z in zip(ex,fees)]
            add(c,np.zeros_like(c),cq,arr,3)
    assert len(H)>0
    b,s,q=np.array(H,dtype='i8'),np.array(S,dtype='i8'),np.array(D,dtype='i8')
    tag=np.array(I,dtype='i1')
    raw=len(b); g=np.gcd.reduce(np.abs(np.c_[b,s,q]),axis=1); b//=g[:,None]; s//=g[:,None];q//=g
    assert np.all((b*b+2*s*s).sum(1)==128*q*q) and np.all((b*s).sum(1)==0)
    assert np.all((1<=q)&(q<=256))
    # Reject source duplicates even when two generators use different coordinate denominators.
    rational=~s.any(1); old=np.c_[U,v]; old//=np.gcd.reduce(np.abs(old),axis=1)[:,None]
    duplicate=np.zeros(len(b),dtype=bool)
    duplicate[rational]=np.isin(keys(np.c_[b[rational],q[rational]]),keys(old))
    parsed=[tuple(sorted(set(map(int,e[e>=0])))) for e in E]
    _,j=np.unique(np.c_[b,s,q],axis=0,return_index=True)
    j=np.sort(j[~duplicate[j]])
    b,s,q,tag=b[j],s[j],q[j],tag[j]
    fee=[parsed[k] for k in j]; lens=np.array(list(map(len,fee)))
    ii=np.repeat(np.arange(len(fee)),lens); ex=np.concatenate(fee).astype('i4')
    assert np.all((ex>=0)&(ex<len(U)))
    ar=(b[ii]*U[ex]).sum(1)-64*q[ii]*v[ex];br=(s[ii]*U[ex]).sum(1)
    assert np.all(positive(ar,br)), 'listed blocker is not a real conflict'
    old_count=len(U)
    matrix=csr_matrix((np.ones(len(ii),'i1'),(ii,ex)),shape=(len(b),old_count))
    match=maximum_bipartite_matching(matrix,perm_type='column')
    owner={k:i for i,k in enumerate(match) if k>=0}
    core=set(np.flatnonzero(match<0)); todo=list(core); paid=set()
    while todo:
        for k in fee[todo.pop()]:
            if k not in paid:
                paid.add(k); nxt=owner.get(k,-1)
                if nxt>=0 and nxt not in core:
                    core.add(nxt); todo.append(nxt)
    if a.keep_matched:
        core=set(range(len(b))); paid=set(ex)
    c=np.array(sorted(core),dtype='i4'); p0=np.array(sorted(paid),dtype='i4'); lmax=int(lens[c].max(initial=0))
    print('raw',raw,'novel',len(b),'class',collections.Counter(tag),'price',collections.Counter(lens),flush=True)
    print('core',len(c),'pay points',len(p0),'core class',collections.Counter(tag[c]),'core prices',collections.Counter(lens[c]),flush=True)
    blockers=np.full((len(c),lmax),-1,dtype='<i4')
    for i,k in enumerate(c):
        blockers[i,:len(fee[k])]=np.searchsorted(p0,fee[k])
    coords=np.zeros((len(c),65),dtype='<i4'); coords[:,:d]=b[c];coords[:,31:31+d]=s[c];coords[:,62]=q[c];coords[:,63]=tag[c];coords[:,64]=c
    target=a.output
    np.savez_compressed(target.with_suffix('.npz'),nums=b[c].astype('i2'),radicals=s[c].astype('i2'),dens=q[c].astype('i2'),kind=tag[c],ids=c,blockers=blockers,paid=p0)
    with target.open('wb') as f:
        np.array([d,len(c),len(p0),lmax],dtype='<i4').tofile(f)
        coords.tofile(f); blockers.tofile(f)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
