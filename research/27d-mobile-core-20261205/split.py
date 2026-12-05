"""Independent exact-angle splitting along every retained or absent Leech ray."""
import argparse
from collections import Counter
from itertools import product
import json
from math import isqrt
from pathlib import Path
import numpy as np


def prepare(a):
    z=np.load(a.stock);X=np.load(a.alternate)['coordinates'] if a.alternate else z['base'];S=z['shell']
    f=np.flatnonzero((X[:,24:]!=0).any(1));tail,iv=np.unique(X[f,24:],axis=0,return_inverse=True);iv=iv.ravel()
    sort=np.argsort(iv);f=f[sort];index=np.r_[0,np.cumsum(np.bincount(iv))[:-1]]
    T=np.ascontiguousarray(X[f,:24].astype('f').T);M=np.empty((len(S),len(tail)),dtype='i2')
    for i in range(0,len(S),512):
        Y=S[i:i+512].astype('f')@T;M[i:i+len(Y)]=np.maximum.reduceat(Y,index,axis=1).astype('i2')
    P,u,v,c=np.unique(M,axis=0,return_index=True,return_inverse=True,return_counts=True);v=v.ravel()
    print(json.dumps(dict(rooms=len(P),tails=len(tail),original=len(X),shell=len(S),expect=int(c.sum()),profile_counts=Counter(c.tolist()))),flush=True)
    np.savez_compressed(a.output,profile=P,witness=u,labels=v,tails=tail,stock=X,root=S)


def palette(d):
    Q=[]
    for k in range(1,d+1):
        w=np.arange(-isqrt(128*k*k),isqrt(128*k*k)+1,dtype='i2');sq=w.astype('i4')**2
        for i in w:
            y=sq[:,None]+sq+int(i)**2;u,v=np.where((y>=24*k*k)&(y<=128*k*k))
            W=np.c_[np.full(len(u),k,'i2'),np.full(len(u),i,'i2'),w[u],w[v]]
            Q.append(W[np.gcd.reduce(abs(W),axis=1)==1])
    return np.concatenate(Q)


def split(a):
    z=np.load(a.profile);M=z['profile'];T=z['tails'];V=palette(a.denom)
    N=128*V[:,0].astype('i8')**2+(V[:,1:].astype('i8')**2).sum(1)
    V0=np.array([isqrt(32*int(u)) for u in N],dtype='i4')
    pole=(z['stock'][:,:24]==0).all(1);E=np.unique(z['stock'][pole,24:],axis=0)
    keep=(V[:,1:].astype('i4')@E.T<=V0[:,None]).all(1);V=V[keep];N=N[keep];V0=V0[keep]
    print(json.dumps(dict(palette=len(V),maxq=a.denom,profiles=len(M))),flush=True)
    Z=np.ascontiguousarray(M.astype('i2'));room=[[] for _ in range(len(Z))];cheap=[[] for _ in range(len(Z))]
    # Products are small signed integers throughout this screen.
    for start in range(0,len(V),1536):
        w=V[start:start+1536];U=w[:,1:].astype('i2')@T.T
        need=V0[start:start+len(w),None]-U;k=w[:,0,None]
        for p in range(0,len(Z),72):
            d=(need[:,None,:]<k[:,None,:]*Z[p:p+72][None,:,:]).sum(2)
            b,c=np.where(d==0)
            for i,j in zip(b,c):room[p+j].append(start+i)
            b,c=np.where((d==1)&((need[:,None,:]+14*k[:,None,:])>=k[:,None,:]*Z[p:p+72][None,:,:]).all(2))
            for i,j in zip(b,c):cheap[p+j].append(start+i)
    D=z['labels'];X=z['stock'];R=z['root'];present={tuple(row[:24]) for row in X[(X[:,24:]==0).all(1)]}
    found=[]
    for j,w in enumerate(room):
        if not len(w):continue
        roots=np.flatnonzero(D==j);deleted=[int(k) for k in roots if tuple(R[k]) not in present];good=V[w].astype('i8');S=N[w]
        if deleted:
            found.append(dict(profile=j,missing=len(deleted),solo=len(w)));np.savez_compressed(a.output.parent/f'insert{j}.npz',owners=deleted[:1],ray=np.c_[good[:1,0,None]*R[deleted[0]],good[:1,1:]])
        for k in range(0,len(w),256):
            d=128*good[k:k+256,0,None]*good[None,:,0]+good[k:k+256,1:]@good[:,1:].T
            u,v=np.where((d<=0)|(4*d*d<=S[k:k+256,None]*S[None,:]));
            if not len(u):continue
            v0=good[[k+u[0],v[0]]];root=int(roots[0]);np.savez_compressed(a.output.parent/f'pair{j}.npz',owners=[root],ray=np.c_[v0[:,0,None]*R[root],v0[:,1:]])
            found.append(dict(profile=j,roots=len(roots),pair=v0.tolist()));break
    print(json.dumps(dict(profiles=len(room),profiles_clear=sum(bool(w) for w in room),profile_direction_total=sum(map(len,room)),
                          roots_clear=int(np.bincount(D,minlength=len(room))[list(map(bool,room))].sum()),profiles_billed=sum(bool(w) for w in cheap),hits=found)),flush=True)
    np.savez_compressed(a.output,all=V,dense_need=[len(j) for j in room],priced=[len(j) for j in cheap],
                        offsets=np.r_[0,np.cumsum(list(map(len,cheap)))],query=np.array(sum(cheap,[]),dtype='i4'))


def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='mode',required=True)
    q=sub.add_parser('prepare');q.add_argument('stock',type=Path);q.add_argument('output',type=Path);q.add_argument('--alternate',type=Path)
    q=sub.add_parser('split');q.add_argument('profile',type=Path);q.add_argument('output',type=Path);q.add_argument('--denom',type=int,default=5)
    a=p.parse_args();{'prepare':prepare,'split':split}[a.mode](a)


if __name__=='__main__':main()
