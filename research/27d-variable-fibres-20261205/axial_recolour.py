"""Solve the paired-midpoint recolouring induced by a new axial head orthoplex."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from numba import njit
from scipy.sparse import csr_matrix
from axial_repack import proof_panel

@njit(cache=True)
def compatibility():
    bad=np.zeros((4,6,6),dtype=np.int16)
    masks=np.zeros((4,6),dtype=np.int16)
    for k in range(1,4):
        for i in range(6):
            for j in range(6):
                b=i//2==j//2 and ((k>>((i^j)&1))&1)==1
                bad[k,i,j]=b
                if not b:
                    masks[k,i]|=1<<j
    return bad,masks

@njit(cache=True)
def ac3(dom,indptr,indices,weight,allowed):
    size=len(dom)
    ready=np.ones(size,dtype=np.bool_)
    q=np.empty(size+1,dtype=np.int32)
    for i in range(size):
        q[i]=i
    start=0;end=size
    while start!=end:
        i=q[start];start=(start+1)%(size+1);ready[i]=False
        d=dom[i]
        for j in range(indptr[i],indptr[i+1]):
            h=indices[j];edge=weight[j];t=dom[h];new=0
            for k in range(6):
                if (t>>k)&1 and (allowed[edge,k]&d):
                    new|=1<<k
            if new==0:
                return False
            if new!=t:
                dom[h]=new
                if not ready[h]:
                    ready[h]=True;q[end]=h;end=(end+1)%(size+1)
    return True

@njit(cache=True)
def colour(dom,base,indptr,indices,values,bad,seed,steps):
    np.random.seed(seed)
    n=len(dom)
    val=base.copy()
    p=np.zeros((n,6),dtype=np.int16)
    for i in range(n):
        if not (dom[i]>>val[i])&1:
            variants=[]
            for j in range(6):
                if (dom[i]>>j)&1:variants.append(j)
            val[i]=variants[np.random.randint(len(variants))]
    for i in range(n):
        for l in range(indptr[i],indptr[i+1]):
            t=bad[values[l],:,val[indices[l]]]
            for k in range(6):
                p[i,k]+=t[k]
    pos=np.full(n,-1,dtype=np.int32)
    bag=np.empty(n,dtype=np.int32);sz=0
    count=0
    for i in range(n):
        nbad=p[i,val[i]]
        count+=nbad
        if nbad and dom[i]&(dom[i]-1):
            bag[sz]=i;pos[i]=sz;sz+=1
    best=count;bestv=val.copy()
    taboo=np.full((n,6),-1,dtype=np.int32)
    for step in range(steps):
        if count==0 or sz==0:
            return count//2,val
        i=bag[np.random.randint(sz)]
        cur=val[i]
        candidates=[]
        best_local=100000
        noise=np.random.random()<.055
        for s in range(6):
            if s==cur or not (dom[i]>>s)&1:continue
            if not noise and taboo[i,s]>=step and p[i,s]>=p[i,cur]:continue
            if noise:
                candidates.append(s)
            else:
                cost=p[i,s]
                if cost<best_local:
                    best_local=cost;candidates=[s]
                elif cost==best_local:
                    candidates.append(s)
        if not len(candidates):continue
        new=candidates[np.random.randint(len(candidates))]
        count+=2*(p[i,new]-p[i,cur])
        val[i]=new
        taboo[i,cur]=step+5+np.random.randint(9)
        if p[i,new]==0:
            where=pos[i];last=bag[sz-1]
            bag[where]=last;pos[last]=where;pos[i]=-1;sz-=1
        for l in range(indptr[i],indptr[i+1]):
            j=indices[l];v=values[l]
            for s in range(6):
                p[j,s]+=bad[v,s,new]-bad[v,s,cur]
            need=p[j,val[j]]>0 and (dom[j]&(dom[j]-1))!=0
            if not need and pos[j]>=0:
                where=pos[j];last=bag[sz-1]
                bag[where]=last;pos[last]=where;pos[j]=-1;sz-=1
            if need and pos[j]<0:
                pos[j]=sz;bag[sz]=j;sz+=1
        if count<best:
            best=count;bestv=val.copy()
    return best//2,bestv

def build(z):
    C,Z,cp=[z[t] for t in ('body','tail','comp56')]
    side=(np.prod(np.where(Z==0,1,Z),axis=1)<0).astype('i2')
    plane=np.argmax(Z==0,axis=1)
    n=int(cp.max())+1
    seed=np.empty(n,dtype='i2');seed[cp]=2*plane
    assert np.array_equal(seed[cp]//2,plane)
    ini,jnp,d=[z[k] for k in ('i','j','d')]
    inside=cp[ini]==cp[jnp]
    assert np.all(side[ini[inside&(d==64)]]!=side[jnp[inside&(d==64)]])
    it=~inside
    assert np.all(d[it]<=48)
    i,j=ini[it],jnp[it]
    k,l=np.minimum(cp[i],cp[j]),np.maximum(cp[i],cp[j])
    p=side[i]^side[j]
    unique=np.unique((k*n+l).astype('i8')*2+p)
    h,j=(unique//2)//n,(unique//2)%n
    v=1<<(unique%2)
    g=csr_matrix((np.r_[v,v].astype('i2'),(np.r_[h,j],np.r_[j,h])),shape=(n,n))
    assert np.all(np.isin(g.data,[1,2,3]))
    return C,cp,side,seed,g

def task(data):
    i,seed,steps,tries=data
    d=DOM[i].copy()
    if not ac3(d,GRAPH.indptr,GRAPH.indices,GRAPH.data,MA):
        return dict(job=i,state='arc_infeasible',conflicts=None)
    best=99999;win=None
    for j in range(tries):
        score,x=colour(d,BASE,GRAPH.indptr,GRAPH.indices,GRAPH.data,BA,seed+j,steps)
        if score<best:
            best=score;win=x
        if not score:break
    if not best:
        c=win[CP]^SIDE
        ar,br,dr=[Z[k] for k in ('i','j','d')]
        tans=np.zeros((len(C),3),dtype='i2')
        for k,t in enumerate(c):
            ii=np.setdiff1d(np.arange(3),[t//2])
            tans[k,ii]=[4,-4 if t%2 else 4]
        assert np.all(dr+np.abs((tans[ar]*tans[br]).sum(1))<=64)
        hit=(C.astype('i8')@BD[CHOSEN[i]].astype('i8'))>=48
        assert np.all(tans[hit,AXIS]==0)
        np.savez_compressed(OUT/f'win{i}.npz',mode=win,tail=tans,idx=CHOSEN[i],frame=ORTH[i],axis=AXIS,
                            donor=BD[CHOSEN[i]])
    return dict(job=i,donor=int(CHOSEN[i]),state='found' if best==0 else 'limit',
                conflicts=int(best),changed=int(np.count_nonzero(win//2!=BASE//2)),
                domains_left=int(np.count_nonzero(d==63)))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('axial',type=Path);p.add_argument('frames',type=Path)
    p.add_argument('output',type=Path);p.add_argument('--axis',type=int,required=True,choices=range(3))
    p.add_argument('--workers',type=int,default=10);p.add_argument('--steps',type=int,default=14000)
    p.add_argument('--tries',type=int,default=2);p.add_argument('--limit',type=int,default=300)
    a=p.parse_args()
    global Z,AXIS,OUT,C,CP,SIDE,BASE,GRAPH,BD,ORTH,CHOSEN,DOM,BA,MA
    Z=np.load(a.phases);A=np.load(a.axial);f=np.load(a.frames)
    OUT=a.output;OUT.mkdir(exist_ok=True,parents=True)
    AXIS=a.axis
    assert int(f['axis'])==AXIS
    C,CP,SIDE,BASE,GRAPH=build(Z)
    _,_,_,forced,_=proof_panel(Z,a)
    BD=A['body'];ORTH=f['frame'];CHOSEN=f['donor_idx']
    BA,MA=compatibility()
    row=np.repeat(np.arange(len(BASE)),np.diff(GRAPH.indptr))
    assert not BA[GRAPH.data,BASE[row],BASE[GRAPH.indices]].any()
    print(json.dumps(dict(vertices=len(BASE),edges=GRAPH.nnz//2,
                          hard=int(np.count_nonzero(GRAPH.data==3)//2),frame_choices=len(ORTH))),flush=True)
    initial=np.full(len(BASE),63,dtype='i2')
    init=forced>=0;initial[init]=3<< (2*forced[init])
    DOM=[]
    Cf=C.astype('f')
    for b,h in zip(CHOSEN,ORTH):
        fp=initial.copy()
        force=(np.abs(Cf@h.astype('f').T).max(1)>32)|(Cf@BD[b].astype('f')>=48)
        fp[CP[force]]&=3<<(2*AXIS)
        DOM.append(fp)
    if not len(ORTH):return
    total=np.array(DOM)
    restrictions=np.count_nonzero((total & (1<<BASE)[None,:])==0,axis=1)
    counts=np.unique(restrictions,return_counts=True)
    print(json.dumps(dict(domain_types=list(zip(counts[0].tolist(),counts[1].tolist())))),flush=True)
    order=np.argsort(restrictions,kind='stable')
    jobs=[];seen=set()
    for i in order:
        if np.any(total[i]==0):continue
        key=bytes(total[i])
        if key in seen:continue
        seen.add(key)
        jobs.append((int(i),int(198889+i),a.steps,a.tries))
    print(json.dumps(dict(viable_domains=len(jobs),selected=min(len(jobs),a.limit))),flush=True)
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for record in pool.map(task,jobs[:a.limit]):
            print(json.dumps(record),flush=True)

if __name__=='__main__':main()
