"""Reduce the jointly priced bank to its matching-deficient components."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    z=np.load(args.input)
    ptr,match,block=z['ptr'],z['match'],z['block']
    reverse=np.full(210108,-1,dtype='i4')
    reverse[match[match>=0]]=np.flatnonzero(match>=0)
    reached=set(np.flatnonzero(match<0).tolist())
    old=set()
    todo=list(reached)
    while todo:
        i=todo.pop()
        for j in block[ptr[i]:ptr[i+1]]:
            if j in old:
                continue
            old.add(j)
            k=reverse[j]
            if k>=0 and k not in reached:
                reached.add(int(k))
                todo.append(int(k))
    A=sorted(reached)
    B=sorted(old)
    loc={j:k+len(A) for k,j in enumerate(B)}
    row=[];col=[]
    for k,i in enumerate(A):
        for j in block[ptr[i]:ptr[i+1]]:
            row.append(k);col.append(loc[j])
    n=len(A)+len(B)
    _,labels=connected_components(coo_matrix((np.ones(len(row),dtype='i1'),(row,col)),
                                               shape=(n,n)).tocsr(),directed=False)
    M=z['rays'].astype('i8')
    codes=[]
    for l in sorted(set(labels)):
        left=np.asarray(A)[labels[:len(A)]==l]
        right=np.asarray(B)[labels[len(A):]==l]
        g=M[left]@M[left].T
        r=(M[left]*M[left]).sum(1)
        p=[];q=[]
        for i,j in zip(*np.where(np.triu(g>0,1))):
            if 4*int(g[i,j])**2>int(r[i])*int(r[j]):
                p.append(int(i));q.append(int(j))
        lookup={v:k for k,v in enumerate(right)}
        edges=[[lookup[j] for j in block[ptr[i]:ptr[i+1]]] for i in left]
        codes.append(dict(source=left.tolist(),old=right.tolist(),peer=[p,q],block=edges))
    print('alternating components',[(len(c['source']),len(c['old'])) for c in codes],flush=True)
    args.output.write_text(json.dumps(codes))


if __name__=='__main__':
    main()
