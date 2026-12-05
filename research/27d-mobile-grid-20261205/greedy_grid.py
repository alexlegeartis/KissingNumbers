"""Finite ejection search over signed points and complete square bundles."""
import argparse
import json
from itertools import product
from pathlib import Path
import numpy as np
from numba import njit
from scipy.sparse import coo_matrix


@njit(cache=True)
def move(x,way,nbr,nptr,need,ptr,menu,mptr,steps,seed):
    np.random.seed(seed)
    N=len(nptr)-1
    used=np.zeros(N,dtype=np.bool_)
    charge=np.zeros(x,dtype=np.int32)
    marked=np.zeros(N,dtype=np.bool_)
    saved=used.copy()
    removed=np.empty(N,dtype=np.int32)
    added=np.empty(12,dtype=np.int32)
    score=0;best=0
    for step in range(steps):
        if step and step%80000==0:
            used=saved.copy()
            charge[:]=0
            for i in np.flatnonzero(used):
                for j in need[ptr[i]:ptr[i+1]]:
                    charge[j]+=1
            score=best
        q=np.random.randint(len(mptr)-1)
        k=0;l=0
        for i in menu[mptr[q]:mptr[q+1]]:
            if used[i]:
                continue
            added[l]=i;l+=1
            for h in nbr[nptr[i]:nptr[i+1]]:
                if used[h] and not marked[h]:
                    marked[h]=True
                    removed[k]=h;k+=1
        if not l:
            continue
        if k>l+12:
            for i in removed[:k]:
                marked[i]=False
            continue
        delta=l-k
        for i in removed[:k]:
            for j in need[ptr[i]:ptr[i+1]]:
                charge[j]-=1
                delta+=charge[j]==0
        for i in added[:l]:
            for j in need[ptr[i]:ptr[i+1]]:
                delta-=charge[j]==0
                charge[j]+=1
        f=(step%80000)/80000.
        temp=.035+way*(1-f)**2
        if delta>=0 or np.random.random()<np.exp(delta/temp):
            score+=delta
            for i in removed[:k]:
                used[i]=False
            for i in added[:l]:
                used[i]=True
        else:
            for i in added[:l]:
                for j in need[ptr[i]:ptr[i+1]]:
                    charge[j]-=1
            for i in removed[:k]:
                for j in need[ptr[i]:ptr[i+1]]:
                    charge[j]+=1
        for i in removed[:k]:
            marked[i]=False
        if score>best:
            best=score
            saved=used.copy()
    return best,np.flatnonzero(saved)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bank',type=Path)
    parser.add_argument('grid',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--seed',type=int,default=1427)
    parser.add_argument('--steps',type=int,default=400000)
    parser.add_argument('--restarts',type=int,default=5)
    args=parser.parse_args()
    M=json.loads((args.bank/'model.json').read_text())
    Z=np.load(args.bank/'pool.npz')
    body=np.load(args.grid)['body']
    rays={r.tobytes():i for i,r in enumerate(Z['rays'].astype('i2'))}
    tails=[x for x in product((-4,0,4),repeat=3)
           if np.count_nonzero(x)==2 and next(q for q in x if q)>0]
    choices=[]
    for a,b in product(tails,repeat=2):
        if np.dot(a,b)==0:
            choices.append(np.array([a,b,a,b],dtype='i2'))
    packs=set()
    for B in body:
        for t in choices:
            vals=np.r_[np.c_[B,t],np.c_[B,-t]]
            add=[rays[x.tobytes()] for x in vals if x.tobytes() in rays]
            if len(add)>=2:
                packs.add(tuple(sorted(add)))
    menu=[];mptr=[0]
    for b in sorted(packs)+[(j,) for j in range(len(rays))]:
        menu.extend(b);mptr.append(len(menu))
    r,r2=M['edges']
    n=len(rays)
    e=coo_matrix((np.ones(2*len(r),dtype='i1'),(r+r2,r2+r)),shape=(n,n)).tocsr()
    old=set(M['drop'])
    ptr=[0];need=[]
    for k,q in enumerate(M['owners']):
        charge=M['blocker'][M['ptr'][k]:M['ptr'][k+1]]
        charge+= [M['old']+i for i in q if i not in old]
        need.extend(sorted(set(charge)));ptr.append(len(need))
    v=np.asarray(need,dtype='i4')
    p=np.asarray(ptr,dtype='i4')
    print(n,'rays',len(packs),'bundles',flush=True)
    best=0
    for run in range(args.restarts):
        _,sel=move(M['old']+196560,1.05,e.indices,e.indptr,v,p,
                   np.array(menu,dtype='i4'),np.array(mptr,dtype='i4'),
                   args.steps,args.seed+131*run)
        selected=set(sel.tolist())
        removals=set()
        owner=set()
        for i in selected:
            removals.update(M['blocker'][M['ptr'][i]:M['ptr'][i+1]])
            owner.update(M['owners'][i])
        refund={j for j,req in zip(M['drop'],M['refund'])
                if j not in owner and set(req).issubset(removals)}
        price=owner-old
        gain=len(selected)-len(removals)-len(price)+len(refund)
        if gain>best:
            best=gain
            record=dict(add=sorted(selected),removed=sorted(removals),paid=sorted(price),
                        restore=sorted(refund),gain=gain,status='HEURISTIC')
            args.output.write_text(json.dumps(record))
            print({k:len(v) if isinstance(v,list) else v for k,v in record.items()},flush=True)
    print('best gain',best,flush=True)


if __name__=='__main__':
    main()
