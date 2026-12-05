"""Price signed algebraic-junction refills after paying two axial head points."""
import argparse
import json
from pathlib import Path
import numpy as np
from numba import njit,prange
from scipy.sparse import csr_matrix,vstack


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


def positive(a,b):
    return ((b==0)&(a>0)) | ((b>0)&((a>=0)|(2*b*b>a*a))) | ((b<0)&(a>0)&(a*a>2*b*b))


@njit(cache=True,parallel=True)
def score(d,ok,lim,old,ceiling):
    out=np.full((len(d),18),32767,dtype=np.int16)
    for i in prange(len(d)):
        z=np.zeros((12,10),np.int16)
        for j in range(len(old)):
            a=d[i,j]
            if a>=40:z[old[j],(a-40)//8]+=1
        for j in range(12):
            for k in range(8,-1,-1):z[j,k]+=z[j,k+1]
        for t in range(18):
            if not ok[i,t]:continue
            c=0
            for j in range(12):c+=z[j,lim[t,j]]
            if c<=ceiling:out[i,t]=c
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('bank',type=Path);p.add_argument('axes',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--coupon',type=int,required=True);p.add_argument('--ceiling',type=int,default=30)
    a=p.parse_args();b=np.load(a.bank);q=np.load(a.axes)
    n=a.coupon;assert 0<=n<144
    O=b['old'];L=b['root'][:,:24];K=b['units'];V=b['body'];T=b['tn'];D=b['den'];W=q['partners'];flags=q['flags'];cols=q['palettes']
    assert np.array_equal(K,q['owners'])
    ra=np.zeros((9,3),dtype='i2');sb=np.zeros_like(ra);sb[:3]=4*np.eye(3,dtype='i2')
    for k in range(3):
        j,m=[i for i in range(3) if i!=k]
        ra[3+2*k:5+2*k,j]=4;ra[3+2*k:5+2*k,m]=[4,-4]
    ra=np.stack((ra,-ra),axis=1).reshape(18,3);sb=np.stack((sb,-sb),axis=1).reshape(18,3)
    cp=q['coupons'];valid=(cp==n);valid[:,:3]|=cp[:,:3]==-1
    ix=np.flatnonzero(valid.any(1));E=q['edges'][ix];B=((L[E[:,0]]+L[E[:,1]])//2).astype('i1');valid=np.repeat(valid[ix],2,axis=1)
    H,kind=np.unique(O[:,24:],axis=0,return_inverse=True);assert len(H)==12
    # Compute the first integral body-product bin that produces a conflict.
    ar=ra.astype('i8')@H.astype('i8').T;sr=sb.astype('i8')@H.astype('i8').T
    bins=np.arange(40,120,8,dtype='i8')
    crit=positive(ar[:,:,None]+bins[None,None,:]-64,sr[:,:,None]);assert crit[:,:,-1].all()
    lim=np.argmax(crit,axis=2).astype('i2')
    F=np.ascontiguousarray(O[:,:24].astype('f').T);P=[];EP=[];r0=[];s0=[]
    for i in range(0,len(B),768):
        h=slice(i,i+768);dots=(B[h].astype('f')@F).astype('i1');assert not np.any(dots%8) and dots.max()<=96
        c=score(dots,valid[h],lim,kind,a.ceiling);j,k=np.where(c<=a.ceiling)
        P.append(B[i+j]);EP.append(E[i+j]);r0.append(ra[k]);s0.append(sb[k])
    P,EP,r0,s0=map(np.concatenate,(P,EP,r0,s0))
    roots=np.flatnonzero(flags[:,n]>=0);e1=W[roots,n];shape=cols[flags[roots,n]]
    SE=np.sort(np.stack((np.broadcast_to(roots[:,None],e1.shape),e1),axis=2),axis=2)
    SE=np.repeat(SE.reshape(-1,2),2,axis=0)
    SS=((L[SE[:,0]]+L[SE[:,1]])//2).astype('i1');h=(2*shape.ravel()[:,None]+np.arange(2)).ravel()
    M=np.r_[np.c_[P,r0,s0],np.c_[SS,ra[h],sb[h]]].astype('i2');EE=np.r_[EP,SE]
    oldM=np.c_[V[D==1],T[D==1],np.zeros(((D==1).sum(),3),'i2')]
    same=set(key(np.r_[oldM,np.c_[O,np.zeros((len(O),3),'i2')]]).tolist())
    mm,first,inv=np.unique(M,axis=0,return_index=True,return_inverse=True);ee=EE[first]
    append=np.array([v not in same for v in key(mm).tolist()]);iv=np.full(len(mm),-1,'i4');iv[append]=np.arange(append.sum())+len(V)
    add=mm[append];en=ee[append];AA=add[:,24:27];BB=add[:,27:];B=add[:,:24]
    # Full geometry of each seeded bridge is permitted but only the paid
    # algebraic axis candidate is forced in the window solver.
    ss=iv[inv[len(P):]].reshape(-1,6);seed=ss[(ss>=0)&(h.reshape(-1,6)<6)];seed=np.unique(seed)
    F1=np.ascontiguousarray(O.astype('f').T);G=[]
    for i in range(0,len(add),384):
        j=slice(i,i+384);u=(np.c_[B[j],AA[j]].astype('f')@F1).astype('i8')-64
        v=(BB[j].astype('f')@F1[24:]).astype('i8')
        G.append(csr_matrix(positive(u,v),dtype='i1'))
    newg=vstack(G,format='csr');N=len(V)
    oldg=csr_matrix((np.ones(len(b['data']),'i1'),b['data'],b['ip']),shape=(N,len(O)))
    g=vstack([oldg,newg],format='csr')
    metadata={k:b[k] for k in ('old','old_owners','root','donor_star','old_star','anchor','units')}
    np.savez_compressed(a.output,**metadata,body=np.r_[V,B],tn=np.r_[T,AA],den=np.r_[D,np.ones(len(B),'i2')],
        sqrt=np.r_[np.zeros((N,3),'i2'),BB],ip=g.indptr,data=g.indices,charge=np.full(g.shape[0],-1,'i4'),
        owners=np.r_[b['owners'],en],fee=2,coupon=n,coupon_body=q['head'][n],axis_seeds=seed)
    print(json.dumps(dict(coupon=n,axis=n//48,local_junctions=len(roots),retained_candidates=len(ix),
                          new_lifts=len(B),new_axis_lifts=int(np.count_nonzero(BB.any(1))),seeds=len(seed),
                          cheapest=int(np.diff(newg.indptr).min()))),flush=True)


if __name__=='__main__':main()
