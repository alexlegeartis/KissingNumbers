"""Reconstruct complete light-frame grids and rank their real cross interfaces."""
import argparse
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'27d-three-octad-gluing-20261205'))
from packet import light_frames, make_options, packet


def populate(Z,maps,chart,label,state):
    I,W,F,ids=packet(Z,chart,label,maps)
    options=make_options()
    old_index=Z['roots'][chart,ids].copy()
    old=Z['shell'][old_index]
    blocks=np.zeros((256,22,27),dtype='i2')
    removed=np.zeros((256,16),dtype=bool)
    moved=np.zeros((256,22),dtype=bool)
    old_at=np.full((256,22),-1,dtype='i4')
    count=np.zeros(256,dtype='i2')
    for s,k in enumerate(state):
        w,f=W[s],F[s]
        if k<0:
            k=0
        take=options[k]
        seen={}
        for i,(a,b,u,v,t,r,p,q) in enumerate(take):
            body=np.zeros(24,dtype='i2')
            body[I]=(u*f[a]+v*f[b])//2
            blocks[s,i,:24]=w+body
            blocks[s,i,24+t]=p;blocks[s,i,24+r]=q
            for ax,sign in ((a,u),(b,v)):
                parent=w.copy();parent[I]+=sign*f[ax]
                j=int(np.flatnonzero((old[s]==parent).all(1))[0])
                seen[j]=True
        moved[s,:len(take)]=True
        removed[s,list(seen)]=True
        keep=np.flatnonzero(~removed[s])
        stop=len(take)+len(keep)
        count[s]=stop
        blocks[s,len(take):stop,:24]=old[s,keep]
        old_at[s,len(take):stop]=old_index[s,keep]
    return dict(block=blocks,count=count,w=W,site=ids,old_index=old_index,old_at=old_at,
                chart=chart,label=label,lifted=moved,trio=Z['trio'])


def rows(p):
    choose=np.arange(22)[None,:]<p['count'][:,None]
    return p['block'][choose]


def interface(A,B):
    X,Y=rows(A).astype('f'),rows(B).astype('f')
    dots=X@Y.T
    i,j=np.where(dots>64)
    hist=np.zeros((len(B['count']),),dtype='i4')
    sites=np.repeat(np.arange(256),B['count'])
    np.add.at(hist,sites[j],1)
    return int(len(i)),int(dots.max()),hist


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('packets',type=Path)
    parser.add_argument('output',type=Path)
    a=parser.parse_args()
    Z=np.load(a.stock)
    maps=light_frames(Z)
    a.output.mkdir(exist_ok=True,parents=True)
    master=np.fromstring((a.packets/'pnew.best').read_text(),sep=' ',dtype='i2')
    P=populate(Z,maps,0,0,master)
    assert np.all((rows(P).astype('i8')**2).sum(1)==128)
    np.savez_compressed(a.output/'packet0.npz',**P)
    scores=[]
    for i in range(1,45):
        opt=np.fromstring((a.packets/f'g{i}.best').read_text(),sep=' ',dtype='i2')
        chart,lab=divmod(i,15)
        B=populate(Z,maps,chart,lab,opt)
        price,peak,hist=interface(P,B)
        scores.append((price,peak,i))
        np.savez_compressed(a.output/f'packet{i}.npz',**B,interface=hist)
    print('cheapest packet interfaces',sorted(scores)[:16],flush=True)


if __name__=='__main__':
    main()
