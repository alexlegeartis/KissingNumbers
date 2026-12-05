"""Solve exact paid windows in a variable, pointwise seam bank."""
import argparse
from collections import Counter
import json
from multiprocessing import get_context
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from ortools.sat.python import cp_model


def one(k):
    rng=np.random.default_rng(A.seed+k);type0=k%5
    goals=[16,26,40,65,90,120,164]
    size=int(rng.choice(goals));ids=P[type0];i=int(rng.choice(ids))
    free=np.zeros(len(O),bool);free[CX.indices[CX.indptr[i]:CX.indptr[i+1]]]=True
    if k%4==0 and kind[i]==2:
        value=key(X[i:i+1,J])[0]
        if value in FIB:
            free[FIB[value]]=True
    q=0
    for r in range(17):
        f=np.flatnonzero(free);q=len(f)
        refs=np.concatenate([RX.indices[RX.indptr[j]:RX.indptr[j+1]] for j in f]) if q else np.empty(0,'i4')
        hit=np.bincount(refs,minlength=len(X));gap=COST-hit
        if q>=size:break
        pick=np.flatnonzero((hit>0)&(gap>0)&(gap<=size-q))
        if not len(pick):break
        h=pick[np.argmax(hit[pick]/(1.+gap[pick])+rng.random(len(pick))*.65)]
        free[CX.indices[CX.indptr[h]:CX.indptr[h+1]]]=True
    f=np.flatnonzero(free)
    refs=np.concatenate([RX.indices[RX.indptr[j]:RX.indptr[j+1]] for j in f]) if len(f) else np.empty(0,'i4')
    hit=np.bincount(refs,minlength=len(X))
    ch=np.flatnonzero(hit==COST);of=np.flatnonzero(free)
    if len(ch)<len(of)+1 or len(ch)>A.max_donors:return 'screen',len(of),len(ch),None
    cand=np.r_[O[of],ch];G=G0[cand][:,cand].tocsr();M=cp_model.CpModel();v=[M.NewBoolVar('') for _ in cand]
    for j in range(len(cand)):
        vv=G.indices[G.indptr[j]:G.indptr[j+1]];vv=vv[vv>j]
        if len(vv):M.AddBoolAnd([v[int(w)].Not() for w in vv]).OnlyEnforceIf(v[j])
    M.Add(sum(v)>=len(of)+1)
    if k%3==0:
        j=np.searchsorted(ch,i);assert ch[j]==i;M.Add(v[len(of)+j]==1)
    for j,w in enumerate(v):M.AddHint(w,int(j<len(of)))
    S=cp_model.CpSolver();S.parameters.max_time_in_seconds=A.seconds;S.parameters.num_search_workers=1;S.parameters.random_seed=(A.seed+k)%2147483647
    q=S.Solve(M);answer=None
    if q in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        need=np.array([S.BooleanValue(v) for v in v]);remain=np.ones(len(O),bool);remain[of]=False
        answer=np.r_[O[remain],cand[need]]
    return S.StatusName(q),len(of),len(ch),answer


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel().tolist()


def main():
    global A,O,COST,CX,RX,G0,X,J,P,FIB,kind
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('bank',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--trials',type=int,default=3000);p.add_argument('--workers',type=int,default=18);p.add_argument('--seconds',type=float,default=2.)
    p.add_argument('--seed',type=int,default=837121);p.add_argument('--max-donors',type=int,default=2700);A=p.parse_args()
    z=np.load(A.bank);X=z['a'];kind=z['kind'];J=z['J'];O=z['old'];N=len(X);i,j=z['i'],z['j']
    R=csr_matrix((np.ones(len(i),'i1'),(i,j)),shape=(N,N));G0=(R+R.T).tocsr()
    CX=G0[:,O].tocsr();xd=np.zeros(N,bool);xd[O]=True;CX=csr_matrix((CX.data, CX.indices, CX.indptr),shape=(N,len(O)))
    COST=np.diff(CX.indptr);COST[xd]=10**8
    RX=CX.T.tocsr();P=[np.flatnonzero((COST<=11)&(kind==d)) for d in (1,2,3,4,2)]
    for j in range(len(P)):
        if not len(P[j]):P[j]=np.flatnonzero(COST<=10)
    uq,iv=np.unique(X[O][:,J],axis=0,return_inverse=True);iv=iv.ravel();FIB={x:np.flatnonzero(iv==i) for i,x in enumerate(key(uq))}
    count=Counter();n=0
    print(json.dumps(dict(old=len(O),n=N,pivots=list(map(len,P)))),flush=True)
    with get_context('fork').Pool(A.workers) as pool:
        for st,p,q,x in pool.imap_unordered(one,range(A.trials),chunksize=1):
            count[st]+=1;n+=1
            if n%100==0:print(n,st,p,q,dict(count),flush=True)
            if x is not None:
                np.savez_compressed(A.output,a=X[x],b=z['b'][x],keep=z['fixed'],selected=x)
                print('gain',len(x)-len(O),flush=True);pool.terminate();break
    print('completed',n,dict(count),flush=True)


if __name__=='__main__':main()
