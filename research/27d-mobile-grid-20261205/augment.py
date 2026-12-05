"""Generate alternate body squares wherever the active stock has paid roots."""
import argparse
from itertools import combinations
from pathlib import Path
import numpy as np


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('grid',type=Path)
    parser.add_argument('parent',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    stock=np.load(args.stock)
    original=np.load(args.grid)
    old=np.load(args.parent)
    omitted=old['omit'] if 'omit' in old.files else old['deleted_leech_indices']
    S=stock['shell']
    W=stock['centres'].reshape(-1,24)
    F=stock['frames'].reshape(-1,8,24)
    roots=stock['roots'].reshape(-1,16)
    paid=np.isin(roots,omitted)
    candidate=np.flatnonzero(paid.sum(1)>=2)
    lookup={r.tobytes():int(i) for i,r in enumerate(S)}
    body=[original['body']]
    owner=[original['owner']]
    for a,b in combinations(range(8),2):
        c=W[candidate]
        u=F[candidate,a]
        v=F[candidate,b]
        new=np.stack([c+(s*u+t*v)//2 for s,t in ((-1,-1),(-1,1),(1,1),(1,-1))],axis=1)
        ends=np.asarray([[lookup[row.tobytes()] for row in q]
                         for q in np.stack([c-u,c+u,c-v,c+v],axis=1)],dtype='i4')
        num=np.isin(ends,omitted).sum(1)
        take=num>=2
        body.append(new[take]);owner.append(ends[take])
    B,E=np.concatenate(body),np.concatenate(owner)
    k,j=np.unique(B.reshape(-1,96),axis=0,return_index=True)
    stats=dict(body=B[j],owner=E[j])
    np.savez_compressed(args.output,**stats)
    print('sites with multiple owner roots already paid',len(candidate),'square menus',len(j),flush=True)


if __name__=='__main__':
    main()
