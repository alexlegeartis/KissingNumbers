"""Generate signed midpoint choices independently on the square import atlas."""
import argparse
from pathlib import Path
import numpy as np
from numba import njit
from menus import lines


def pair_caps(tail1, tail2, scale1, scale2):
    """Integer upper bound for body products with rational or radical tails."""
    d=(tail1.astype('i8') @ tail2.astype('i8').T)
    ab=scale1[:,None]+scale2[None,:]
    d[ab==2]*=2
    r=ab==1
    calc=np.floor(np.sqrt(2*d[r]**2)).astype('i8')
    assert np.all(calc**2<=2*d[r]**2)
    assert np.all((calc+1)**2>2*d[r]**2)
    d[r]=np.where(d[r]>0,calc+1,np.where(d[r]<0,-calc,0))
    return 64-d


@njit
def filter_block(dot, codes, caps, budget):
    I=[];J=[]
    n,k=dot.shape[0],caps.shape[0]
    for i in range(n):
        count=np.zeros(k,dtype=np.int32)
        for j in range(dot.shape[1]):
            top=int(dot[i,j])
            if top<=32:
                continue
            code=codes[j]
            for t in range(k):
                if top>caps[t,code]:
                    count[t]+=1
        for t in range(k):
            if count[t]<=budget:
                I.append(i);J.append(t)
    return I,J


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('witness',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--cost',type=int,default=24)
    args=parser.parse_args()
    stock=np.load(args.folder/'cycles.npz')
    q,ii=np.unique(stock['body'].reshape(-1,24),axis=0,return_index=True)
    owner=stock['owners'].reshape(-1,2)[ii]
    C=np.load(args.witness)
    a=C['a'].astype('i2')
    b=C['b'].astype('i2')
    e=C['owners']
    prefix=len(e)
    occupied=np.unique(e)
    T=np.r_[lines(),-lines()].astype('i2')*4
    radical=((T*T).sum(1)==16).astype('i1')
    St=np.where((b[:prefix,24:]!=0).any(1)[:,None],b[:prefix,24:],a[:prefix,24:])
    idx={tuple(t):i for i,t in enumerate(T.tolist())}
    label=np.array([idx[tuple(t)] for t in St.tolist()],dtype='i2')
    caps=pair_caps(T,T,radical,radical).astype('i2')
    v=a[:prefix,:24].astype('f').T.copy()
    new_i=[];new_j=[]
    for p in range(0,len(q),192):
        u=(q[p:p+192].astype('f')@v).astype('i1')
        i,j=filter_block(u,label,caps,args.cost)
        new_i.extend(p+np.array(i,dtype='i4'));new_j.extend(j)
    i=np.asarray(new_i,dtype='i4');j=np.asarray(new_j,dtype='i4')
    I=np.c_[q[i].astype('i2'),T[j],radical[j]]
    old=np.c_[a[:prefix,:24],T[label],radical[label]]
    def key(x):
        return np.ascontiguousarray(x,dtype='i2').view('V56').ravel()
    mask=~np.isin(key(I),key(old))
    i,j=i[mask],j[mask]
    print('fresh signed candidates',len(i),flush=True)
    ptr=[0];blocks=[]
    for p in range(0,len(i),192):
        B=q[i[p:p+192]]
        c=j[p:p+192]
        dots=(B.astype('f') @ a[:,:24].astype('f').T).astype('i2')
        fail=np.c_[dots[:,:prefix]>caps[c[:,None],label],
                   dots[:,prefix:]>pair_caps(T[c],a[prefix:,24:],radical[c],
                                             np.zeros(len(a)-prefix,dtype='i1'))]
        for indices in fail:
            hot=np.flatnonzero(indices);blocks.extend(hot.tolist());ptr.append(len(blocks))
    np.savez_compressed(args.output,body=q[i],tails=T[j],radical=radical[j],
                       owner=owner[i],old_owner=e,old_rows=len(a),occupied=occupied,
                       ptr=ptr,block=blocks)


if __name__=='__main__':
    main()
