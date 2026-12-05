"""Seed larger modules with character-compatible Golay transplants."""
import argparse
import json
from pathlib import Path
import numpy as np


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('scaffold',type=Path);p.add_argument('warm',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--grow',type=int,default=3);p.add_argument('--take',type=int,default=40);p.add_argument('--scan',type=int,default=64);p.add_argument('--sample',type=int,default=576)
    p.add_argument('--seed',type=int,default=89819);a=p.parse_args();rng=np.random.default_rng(a.seed)
    F=np.load(a.stock)['shell'];D=np.load(a.scaffold);Z=np.load(a.warm);G=Z['orbit'];phase=len(G);axes=Z['axes'].reshape(-1,2)
    I=D['I'];P=D['centre'];old=Z['anchors'];sz=Z['sizes'];L=Z['xyz'][:int(sz.sum())].astype('f8');cut=np.r_[0,np.cumsum(sz)]
    # Differences between words in one exceptional-coordinate slice recover
    # the exact group of Leech coordinate sign changes.
    X=F[np.abs(F[:,0])==6];B=(X<0).astype('i2');sg=1-2*(B^B[0]);Q=np.ones((len(sg),27),'i2');Q[:,:24]=sg;Q[:,24+axes[:,1]]=sg[:,I[axes[:,0]]]
    lookup={tuple(x):j for j,x in enumerate(Q)};assert all(tuple(x) in lookup for x in G)
    todo=set(range(len(Q)));rep=[]
    while todo:
        k=min(todo);r=Q[k];rep.append(r);h={lookup[tuple(r*g)] for g in G};assert h<=todo;todo-=h
    Q=np.array(rep);assert len(Q)*phase==4096
    index={tuple(h):i for i,h in enumerate(P)}
    def key(h):return min(tuple(y) for y in P[h]*G[:,I])
    allY=[L[cut[i]:cut[i+1]] for i in range(len(sz))];pos=old.tolist();used={key(j) for j in pos};bank=[]
    for i,W in enumerate(allY):
        H=P[pos[i]]*Q[:,I]
        for k,r in enumerate(Q):
            v=index[tuple(H[k])];u=key(v)
            if u not in used:bank.append((i,k,v,u))
    cur=np.concatenate(allY);plan=[]
    for step in range(a.grow):
        world=(cur[None,:,:]*G[:,None,:]).reshape(-1,27);batch=[];pair=np.ascontiguousarray(world.astype('f').T)
        subset=np.ascontiguousarray(world[rng.choice(len(world),min(a.sample,len(world)),replace=False)].astype('f').T)
        for i,k,v,u in bank:
            if u not in used:batch.append((i,k,v,u))
        def material(j):
            i,k,v,u=batch[j];return allY[i]*Q[k]
        shortlist=[]
        bt=np.array([len(allY[s]) for s,k,v,u in batch]);
        for r in np.unique(bt):
            ix=np.flatnonzero(bt==r)
            for j in range(0,len(ix),32):
                ids=ix[j:j+32];W=np.array([material(i) for i in ids]);raw=W.astype('f').reshape(-1,27)@subset
                d=np.maximum(0,(raw.reshape(len(ids),r,-1)-.4998));score=(d*d).sum(axis=(1,2))/r;shortlist.extend(zip(score.tolist(),ids.tolist()))
        scores=[]
        for _,j in sorted(shortlist)[:a.scan]:
            Y=material(j);d=np.maximum(0,Y.astype('f')@pair-.4998);sub=np.argsort((d*d).sum(1))[:a.take];s=float((d[sub]**2).sum());scores.append((s,j,sub,float(d[sub].max())))
        m,j,sub,best=min(scores,key=lambda x:x[0]);i,k,c,v=batch[j];used.add(v);pos.append(c);cur=np.r_[cur,material(j)[sub]]
        plan.append(dict(source=int(old[i]),anchor=c,rows=len(sub)*phase,peak=best+.4998,penalty=m));print(json.dumps(plan[-1]),flush=True)
    Y=(cur[None,:,:]*G[:,None,:]).reshape(-1,27);headsz=np.r_[sz, np.array([s['rows']//phase for s in plan])]
    data=dict(Z);data.update(xyz=Y,anchors=pos,sizes=headsz,maxdot=max(x['peak'] for x in plan),grafts=json.dumps(plan));np.savez_compressed(a.output,**data)
    print(json.dumps(dict(old=len(Z['xyz']),new=len(Y),grown=len(plan),phase=phase,bank=len(bank))),flush=True)


if __name__=='__main__':main()
