"""Generate starts by folding the original six-tail square frames into three dimensions."""
import argparse
from itertools import product
from pathlib import Path
import numpy as np
from menus import lines, menu
from windows import data


def matches(ids):
    if not ids:
        yield []
        return
    lead,*rest=ids
    for j in rest:
        for t in matches([r for r in rest if r!=j]):
            yield [(lead,j),*t]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    X,_,allowed,_,_,_,_=data(args.folder,'split')
    f=Path(__file__).resolve().parents[2] / 'verifications/improved/dim30-row-midpoint-packing/data/coordinates30.npz'
    with np.load(f) as z:
        a=z['points'].astype('i2')
    q=a[(a[:,24:]**2).sum(1)==32]
    label={}
    for x in q:
        key=x[:24].tobytes()
        if key in label:
            assert np.array_equal(label[key],-x[24:])
        else:
            label[key]=x[24:]
    stock=X['body']
    ok=np.array([all(x.astype('i2').tobytes() in label for x in s) for s in stock])
    i=np.flatnonzero(ok)
    tails=np.array([[label[x.astype('i2').tobytes()] for x in stock[j]] for j in i])
    L=lines().astype('i4')
    S=menu('split')
    powers=np.array([1,9,81,729])
    table=np.full(9**4,-1,dtype='i2')
    table[S@powers]=np.arange(len(S))
    starts=[]
    for ij in matches(list(range(6))):
        for signs in product([-1,1],repeat=3):
            T=np.array([tails[...,a]+s*tails[...,b] for (a,b),s in zip(ij,signs)]).transpose(1,2,0)
            n=(T*T).sum(-1)
            p=(T@L.T)**2
            j=np.argmax(p/(L*L).sum(1),axis=2)
            rms=np.take_along_axis(p,j[...,None],axis=2)[...,0]
            valid=(n>0)&(rms==n*(L[j]**2).sum(2))
            group=table[j@powers]
            valid=valid.all(1)&(group>=0)
            valid &= ((allowed[i]>>np.maximum(group,0).astype('u8'))&1)!=0
            start=np.full(len(allowed),-1,dtype='i2')
            start[i[valid]]=group[valid]
            starts.append(start)
    out=np.array(starts,dtype='i2')
    counts=(out>=0).sum(1)
    print(len(out),'folds. eligible square counts',int(counts.min()),int(counts.max()),flush=True)
    with args.output.open('wb') as f:
        f.write(np.array(out.shape,dtype='i4').tobytes())
        f.write(out.tobytes())


if __name__=='__main__':
    main()
