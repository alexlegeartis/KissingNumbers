"""Recombine complete grids with a verified three-octad assembly."""
import argparse
from itertools import permutations, product
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'27d-three-octad-gluing-20261205'))
from packet import light_frames,make_options,packet


def key(a):
    s=np.ascontiguousarray(a,dtype='i2')
    return s.view(f'V{s.shape[1]*2}').ravel()


def coordinates(Z,args):
    if 'full' in Z.files:
        return np.c_[Z['a'],Z['b']]
    S=np.load(args.stock)['shell']
    equator=np.pad(S,((0,0),(0,3)))
    F=equator[~np.isin(np.arange(len(S)),Z['omit'])]
    return np.r_[np.c_[F,np.zeros_like(F)],np.c_[Z['a'],Z['b']]]


def full_grid(S,ids,state,maps,stock):
    chart,label=divmod(ids,15)
    I,W,F,_=packet(stock,chart,label,maps)
    count=0;void=[];values=[]
    options=make_options()
    for i,k in enumerate(state):
        if k<0:
            continue
        w,f=W[i],F[i]
        for a,b,u,v,t,r,p,q in options[k]:
            l,h=w.copy(),w.copy()
            l[I]+=u*f[a]
            h[I]+=v*f[b]
            void.extend((l,h))
            row=np.zeros(27,dtype='i2')
            row[:24]=(l+h)//2;row[24+t]=p;row[24+r]=q
            values.append(row)
        count+=len(options[k])//2
    roots=np.unique(np.array(void),axis=0)
    A=np.array(values)
    dot=A.astype('f')@A.astype('f').T
    # The independent exact integer grid check needs only this dense interface
    # and the geometric midpoint argument for the retained Leech roots.
    assert not (np.triu(dot,1)>64).any()
    assert np.all((A*A).sum(1)==128)
    mask=np.isin(key(S),key(roots))
    assert mask.sum()==len(roots)==count
    T=np.array([[x,y,z] for x in (-8,0,8) for y in (-8,0,8) for z in (-8,0,8)
                if sum(t!=0 for t in (x,y,z))==2],dtype='i2')
    X=np.r_[np.pad(S[~mask],((0,0),(0,3))),A,np.pad(T,((0,0),(24,0)))]
    return np.c_[X,np.zeros_like(X)]


def merge(A,B):
    ka,kb=key(A),key(B)
    ia=np.isin(ka,kb)
    ib=np.isin(kb,ka)
    C,D=A[~ia],B[~ib]
    M=C[:,:27].astype('f')@D[:,:27].astype('f').T+2*(C[:,27:].astype('f')@D[:,27:].astype('f').T)
    Q=C[:,:27].astype('f')@D[:,27:].astype('f').T+C[:,27:].astype('f')@D[:,:27].astype('f').T
    m=(M-64).astype('i4');q=Q.astype('i4')
    bad=((q==0)&(m>0)) | ((q>0)&((m>=0)|(2*q*q>m*m))) | ((q<0)&(m>0)&(m*m>2*q*q))
    i,j=np.where(bad)
    G=csr_matrix((np.ones(len(i),dtype='i1'),(i,j)),shape=bad.shape)
    match=maximum_bipartite_matching(G,perm_type='column')
    inverse=np.full(len(D),-1,dtype='i4')
    inverse[match[match>=0]]=np.flatnonzero(match>=0)
    reached=set(np.flatnonzero(match<0).tolist())
    explored=set()
    todo=list(reached)
    while todo:
        k=todo.pop()
        for v in G.indices[G.indptr[k]:G.indptr[k+1]]:
            if v==match[k] or v in explored:
                continue
            explored.add(v)
            u=inverse[v]
            if u>=0 and u not in reached:
                reached.add(int(u));todo.append(int(u))
    keep1=np.isin(np.arange(len(C)),list(reached))
    keep2=~np.isin(np.arange(len(D)),list(explored))
    assert not bad[keep1][:,keep2].any()
    result=np.r_[A[ia],C[keep1],D[keep2]]
    assert len(result)==int(ia.sum())+len(C)+len(D)-int((match>=0).sum())
    return result,int(keep2.sum())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('packets',type=Path)
    parser.add_argument('base',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--passes',type=int,default=3)
    parser.add_argument('--tail-resamples',type=int,default=0)
    args=parser.parse_args()
    stock=np.load(args.stock)
    maps=light_frames(stock)
    S=stock['shell']
    A=coordinates(np.load(args.base),args)
    best=len(A)
    choices=list(product(list(permutations(range(3))),list(product((-1,1),repeat=3))))
    rng=np.random.default_rng(2160)
    for k in range(args.passes):
        start=best
        for i in np.random.default_rng(2160+k).permutation(45):
            path=args.packets/f'g{i}.best'
            chosen=np.fromstring(path.read_text(),sep=' ',dtype='i2')
            Z=full_grid(S,i,chosen,maps,stock)
            variants=[((0,1,2),(1,1,1))]
            variants.extend(choices[j] for j in rng.choice(len(choices),args.tail_resamples,replace=False))
            for perm,sign in variants:
                B=Z.copy()
                B[:,24:27]=Z[:,24+np.array(perm)]*np.array(sign,dtype='i2')
                C,new=merge(A,B)
                if len(C)>best:
                    A=C;best=len(C)
                    print('pass',k,'grid',i,'best',best,'kept grid-exclusive',new,flush=True)
                    np.savez_compressed(args.output,a=A[:,:27],b=A[:,27:],count=len(A),last=int(i),full=True)
        if best==start:
            break
    print('final count',best,flush=True)


if __name__=='__main__':
    main()
