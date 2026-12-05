"""Form exact geometric conflicts and equatorial owner incidence for signed lifts."""
import argparse
import json
from pathlib import Path
import numpy as np
from signed_pool import pair_caps


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pool',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--cost',type=int,default=24)
    args=parser.parse_args()
    with np.load(args.pool) as z:
        body,tail,r,owner,old,ptr,block=[z[x] for x in
            ('body','tails','radical','owner','old_owner','ptr','block')]
        select=np.flatnonzero(np.diff(ptr)<=args.cost)
    q=body[select].astype('f')
    t=tail[select]
    r=r[select]
    nt=len(q)
    print('encoding',nt,'signed rows',flush=True)
    by_root={}
    for i,ends in enumerate(old.tolist()):
        for v in ends:
            by_root.setdefault(v,[]).append(i)
    active=set()
    roots=set()
    blockers=[block[ptr[j]:ptr[j+1]].tolist() for j in select]
    for e in blockers:
        active.update(e)
    todo=list(active & set(range(len(old))))
    while todo:
        u=todo.pop()
        for v in old[u]:
            roots.add(int(v))
            for w in by_root[v]:
                if w not in active:
                    active.add(w)
                    todo.append(w)
    incidence={v:by_root[v] for v in sorted(roots)}
    row=[];col=[]
    for start in range(0,nt,192):
        end=min(start+192,nt)
        d=q[start:end]@q.T
        b=pair_caps(t[start:end],t,r[start:end],r)
        u,v=np.where((d>b)&(np.arange(start,end)[:,None]<np.arange(nt)))
        row.extend((u+start).tolist())
        col.extend(v.tolist())
    result=dict(selection=select.tolist(),root=owner[select].tolist(),block=blockers,
                incompatible=[row,col],incidence=incidence,occupied=np.unique(old).tolist())
    args.output.write_text(json.dumps(result))
    print('peer conflicts',len(row),'movable original points',len(active),flush=True)


if __name__=='__main__':
    main()
