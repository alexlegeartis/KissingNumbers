"""Join low-clash rational lifts with complete, potentially expensive five-stars."""
import argparse
import json
from pathlib import Path
import numpy as np
from numba import njit


@njit(cache=True)
def block(d, t, signs, den):
    n,m=d.shape
    u=[];v=[]
    for i in range(n):
        for j in range(m):
            a=(int(d[i,j])-64)*int(den[i]);b=int(t[i,signs[j]])
            if a+b>0:u.append(i);v.append(2*j)
            if a-b>0:u.append(i);v.append(2*j+1)
    return np.asarray(u,np.int32),np.asarray(v,np.int32)


def key(a):
    return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('stock',type=Path);p.add_argument('stars',type=Path)
    p.add_argument('prices',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--ceiling',type=int,default=26);p.add_argument('--seed',type=int,default=86131)
    p.add_argument('--stars-per-root',type=int,default=3)
    a=p.parse_args()
    s=np.load(a.stock);p0=np.load(a.phases);star=np.load(a.stars);z=np.load(a.prices)
    b=s['body']; edge=s['edges']; m=p0['body'];t=p0['tail']
    sz=len(s['units']);old_pos=s['old_pos']; source=np.empty((2*len(m),27),dtype='i2')
    source[:, :24]=np.repeat(m,2,axis=0);source[:,24:]=np.stack((t,-t),axis=1).reshape(-1,3)
    roots=np.c_[p0['shell'][s['units']],np.zeros((sz,3),dtype='i2')]
    P=z['tails']; den=z['den'] if 'den' in z.files else np.ones(len(P),dtype='i2')
    rows,tt=np.where(z['cost']<=a.ceiling)
    j=z['stock_rows'][rows];d=den[tt]; U=np.c_[b[j].astype('i2')*d[:,None],P[tt],d]
    # Native tail order must match the star catalogue exactly.
    native=P[den==1]
    assert len(native)==12 and np.array_equal(native,native[np.lexsort(native.T[::-1])])
    win=star['possibilities']; orders=star['tail_choices'];rng=np.random.default_rng(a.seed)
    combo=[];anchor=[];where=[]
    ek=edge[:,0].astype('i8')*sz+edge[:,1]
    eord=np.argsort(ek);ek=ek[eord]
    for r in np.flatnonzero(star['root_counts']):
        sel=np.flatnonzero(win[r,:,0]>=0)
        # Include up to the stated number of different five-tail signatures.
        for k in rng.permutation(sel)[:a.stars_per_root]:
            pair=win[r,k].astype('i4')
            h=np.minimum(r,pair).astype('i8')*sz+np.maximum(r,pair)
            loc=np.searchsorted(ek,h);assert np.array_equal(ek[loc],h)
            q=eord[loc];w=np.c_[b[q],native[orders[k]],np.ones(5,dtype='i2')]
            combo.append(w);anchor.append(r);where.append(q)
    n=len(U); al=np.r_[U,np.asarray(combo).reshape(-1,28)].astype('i2')
    body_id=np.r_[j,np.asarray(where).reshape(-1)]
    au,k0,inv=np.unique(al,axis=0,return_index=True,return_inverse=True)
    body_id=body_id[k0];dd=au[:,-1];A=(au[:,:24]//dd[:,None]).astype('i1');T=au[:,24:27]
    old_key=np.sort(key(np.c_[source,np.ones(len(source),'i2')]))
    discard=np.isin(key(au),old_key)
    conv=np.full(len(au),-1,dtype='i4');conv[~discard]=np.arange(np.count_nonzero(~discard))
    ids=conv[inv[n:]].reshape(-1,5)
    # A -1 in a star means a pre-existing lift. Record which one explicitly.
    old_order=np.argsort(key(source));keys=key(source)[old_order]
    combo=np.asarray(combo).reshape(-1,28)
    o=np.zeros(ids.size,dtype=np.int32)-1;ff=ids.ravel()<0
    o[ff]=old_order[np.searchsorted(keys,key(combo[ff,:27]))]
    bd=A[~discard];tn=T[~discard];dn=dd[~discard];e=edge[body_id[~discard]]
    Ts,typ=np.unique(t,axis=0,return_inverse=True);G=np.ascontiguousarray(m.astype('f').T)
    ei=[];ej=[]
    for k in range(0,len(bd),384):
        h=slice(k,k+384);d0=(bd[h].astype('f')@G).astype('i1');q=tn[h]@Ts.T
        i1,j1=block(d0,q,typ,dn[h]);ei.append(i1+k);ej.append(j1)
    row=np.concatenate(ei);col=np.concatenate(ej);counts=np.bincount(row,minlength=len(bd))
    ip=np.r_[0,np.cumsum(counts)]
    assert np.all(np.diff(row)>=0)
    print(json.dumps(dict(donors=len(bd),star_seeds=len(ids),edges=len(row),min=int(counts.min()),max=int(counts.max()),
                          cheap=int((counts<=a.ceiling).sum()),genuine_rational=int((dn>1).sum()))),flush=True)
    np.savez_compressed(a.output,body=bd,tn=tn,den=dn,owners=e,data=col,ip=ip,
                        old=source,old_owners=np.repeat(edge[old_pos],2,axis=0),root=roots,
                        donor_star=ids,old_star=o.reshape(ids.shape),anchor=anchor,units=s['units'])


if __name__=='__main__':main()
