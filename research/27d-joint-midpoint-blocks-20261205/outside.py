"""Find new owning roots around the block switches, not just old deletions."""
import argparse
import json
from pathlib import Path
import numpy as np
from numba import njit,prange
from price import palette


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


@njit(cache=True,parallel=True)
def costs(d,h,need,kind,cut,ceiling):
    q=np.full((len(d),len(need)),32767,dtype=np.int16)
    for i in prange(len(d)):
        z=np.zeros((12,10),np.int16)
        heavy=0
        for j in range(len(kind)):
            a=d[i,j]
            if a<40:continue
            if a>96:
                heavy+=1
                if heavy>ceiling:break
            z[kind[j],(a-40)//8]+=1
        if heavy>ceiling:continue
        for j in range(12):
            for k in range(8,-1,-1):z[j,k]+=z[j,k+1]
        for k in range(len(need)):
            if h[i,0]<need[k,0] or h[i,1]<need[k,1] or h[i,2]<need[k,2]:continue
            p=0
            for z0 in range(12):p+=z[z0,cut[k,z0]]
            if p<=ceiling:q[i,k]=p
    return q


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('stock',type=Path);p.add_argument('rewired',type=Path)
    p.add_argument('output',type=Path);p.add_argument('--ceiling',type=int,default=44)
    p.add_argument('--expand',action='store_true')
    p.add_argument('--extra-anchors',type=Path)
    a=p.parse_args();z=np.load(a.phases);s=np.load(a.stock);w=np.load(a.rewired)
    L=z['shell'];X=z['base'];G=X[z['guards']];old=X[z['mid']]
    O=np.r_[old[~np.isin(key(old),key(w['remove']))],w['add']]
    T,typ=np.unique(O[:,24:],axis=0,return_inverse=True);assert len(T)==12
    pi=np.unique(w['owners'])
    if a.extra_anchors:
        z0=np.load(a.extra_anchors);pi=np.union1d(pi,z0['root_units'][z0['root_counts']>0])
    rt=L[pi].astype('f')
    F=L.astype('f').T
    groups=[]
    for i in range(0,len(rt),48):
        u,v=np.where(rt[i:i+48]@F==64);groups.append(np.c_[pi[u+i],v])
    E=np.concatenate(groups);E=E[~np.isin(E[:,1],s['units'])]
    B=((L[E[:,0]]+L[E[:,1]])//2).astype('i1');assert np.all((B.astype('i2')**2).sum(1)==96)
    assert len(np.unique(key(B)))==len(B)
    P,den=palette(a.expand);P=P.astype('i8');D=den.astype('i8')[:,None]
    cap=(np.abs(8*P)+D-1)//D
    dot=P@T.astype('i8').T
    cut=np.maximum(0,(24*D-dot)//(8*D)+1).astype('i2');assert cut.max()<10
    H=[]
    for k in range(3):
        un=np.zeros(3);un[k]=8
        plus=G[(G[:,24:]==un).all(1),:24];minus=G[(G[:,24:]==-un).all(1),:24]
        assert len(plus)==48 and np.array_equal(np.sort(key(plus)),np.sort(key(minus)))
        H.append(plus)
    H=np.concatenate(H).astype('f').T
    poles=G[(G[:,:24]==0).all(1),24:]
    assert (P@poles.astype('i8').T<=64*D).all()
    M=np.ascontiguousarray(O[:,:24].astype('f').T)
    rows=[];phase=[];charges=[];head=0
    for i in range(0,len(B),768):
        V=B[i:i+768].astype('f');hh=(64-(V@H).reshape(-1,3,48).max(2)).astype('i2')
        ids=np.flatnonzero((hh[:,None]>=cap).all(2).any(1));head+=len(ids)
        if not len(ids):continue
        d0=(V[ids]@M).astype('i1');assert np.all(d0%8==0)
        c=costs(d0,hh[ids],cap,typ,cut,a.ceiling)
        u,v=np.where(c<=a.ceiling)
        rows.append(i+ids[u]);phase.append(v);charges.append(c[u,v])
    row,ph,charge=map(np.concatenate,(rows,phase,charges))
    hist=np.bincount(charge,minlength=a.ceiling+1)
    print(json.dumps(dict(owner_roots=len(rt),chords=len(E),head_eligible=head,priced_signed=len(row),
                         unique_bodies=len(np.unique(row)),exterior_owners=len(np.unique(E[row,1])),cost_hist=hist.tolist())),flush=True)
    np.savez_compressed(a.output,body=B[row],edges=E[row],tn=P[ph],den=den[ph],cost=charge,occupied=O)


if __name__=='__main__':main()
