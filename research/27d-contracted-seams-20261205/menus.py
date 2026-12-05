"""Whole-class orthoplexes, directed triangles and square-plus-axis hybrids."""
import argparse
from collections import Counter
import json
from itertools import combinations,permutations,product
from pathlib import Path
import numpy as np


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


def pos(a,b):
    a=a.astype('i8',copy=False);b=b.astype('i8',copy=False)
    return ((b==0)&(a>0)) | ((b>0)&((a>=0)|(2*b*b>a*a))) | ((b<0)&(a>0)&(a*a>2*b*b))


def bank0():
    # Units in an abstract orthonormal frame. First eight body, then three tails.
    base=np.eye(11,dtype='i2')*8;P=[];lookup={};kind=[];menu=[]
    def row(a,b=None):
        if b is None:b=np.zeros(11,'i2')
        x=tuple(np.r_[a,b]);k=lookup.get(x)
        if k is None:k=len(P);lookup[x]=k;P.append(x)
        return k
    def put(s,k):
        menu.append(tuple(sorted(s)));kind.append(k)
    R=[[row(u),row(-u)] for u in base[:8]]
    def addroot(omit):return [r for i in range(8) if i not in omit for r in R[i]]
    def square(i,j,u,v,phase):
        for e,f in product((-1,1),repeat=2):
            b0=(e*base[i]+f*base[j])//2
            tt=(base[8+u]+phase*e*f*base[8+v])//2
            yield row(b0+tt);yield row(b0-tt)
    def split(i,u):
        for e,f in product((-1,1),repeat=2):yield row(np.zeros(11,'i2'),(e*base[i]+f*base[8+u])//2)
    put(addroot(set()),0)
    for i,j in combinations(range(8),2):
        for u,v in combinations(range(3),2):
            t=3-u-v
            for phase in (-1,1):
                s=list(square(i,j,u,v,phase));put(addroot({i,j})+s,1)
                for k in range(8):
                    if k not in (i,j):put(addroot({i,j,k})+s+list(split(k,t)),3)
    for ids in combinations(range(8),3):
        for a,b,c in permutations(range(3)):
            put(addroot(set(ids))+list(split(ids[0],a))+list(split(ids[1],b))+list(split(ids[2],c)),4)
            for sig in product((-1,1),repeat=3):
                for direction in (-1,1):
                    s=addroot(set(ids));tail=(a,b,c)
                    for ix in range(3):
                        nx=(ix+direction)%3
                        for e,f in product((-1,1),repeat=2):
                            r=(e*base[ids[ix]]+f*base[ids[nx]]+e*sig[ix]*base[8+tail[ix]]-f*sig[nx]*base[8+tail[nx]])//2
                            s.append(row(r))
                    put(s,2)
    a,b=np.asarray(P,dtype='i2').reshape(-1,2,11).transpose(1,0,2)
    p0=a@a.T+2*(b@b.T);p1=a@b.T+b@a.T
    assert np.all(p0.diagonal()==64) and not p1.diagonal().any()
    for s in menu:
        assert len(set(s))==len(s)
        x=np.asarray(s);j,k=np.triu_indices(len(x),1)
        assert not pos(p0[x[j],x[k]],p1[x[j],x[k]]).any()
    asg,idx=np.unique(np.array([tuple(t)+(-1,)*(22-len(t)) for t in menu],dtype='i2'),axis=0,return_index=True)
    return a,b,asg,np.array(kind)[idx]


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--per-kind',type=int,default=80);p.add_argument('--seed',type=int,default=29861)
    a=p.parse_args();z=np.load(a.stock);Q=z['graph'].reshape(135,32,135,32).max((1,3));J=z['J'];K=z['K'];W=z['projection'].reshape(135,32,16)
    C=z['clean_native'];S=z['clean_site'];a0,b0,M,knd=bank0();bits=np.arange(len(M))
    A=[];B=[];owner=[];limit=len(a0)
    for k,F in enumerate(z['frames']):
        XA=a0@F;XB=b0@F;assert np.all(XA%8==0)&np.all(XB%8==0)
        A.append(XA//8);B.append(XB//8)
    # Calibrate all literal choices to the heavy, pure Barnes-Wall and pole
    # exterior. Heavy residual and maximal body-product tables are exact.
    HA=np.pad(z['heavy_resid'],((0,0),(0,3))).astype('i2');H=np.r_[HA,z['poles'][:,K]]
    hard=np.c_[z['heavy_max'].reshape(135,32,-1).max(1),np.zeros((135,12),'i1')].astype('i2')
    Z=[];party=[];sizes=[]
    for k in range(135):
        J0=np.flatnonzero(S//32==k);cur=C[J0][:,K];same=len(np.unique(cur,axis=0))==len(cur)//32
        if same:
            k0=np.unique(cur,axis=0);Z.append(k0);party.extend([k]*len(k0));sizes.append(len(k0))
        else:
            # Keep these two source charts verbatim in every trial.
            sizes.append(-1)
    OR=np.concatenate(Z).astype('i2');PC=np.array(party,'i2');E=np.flatnonzero(np.asarray(sizes)==-1)
    EX=C[np.isin(S//32,E)];exr,rev=np.unique(EX[:,K],axis=0,return_inverse=True)
    SQ=np.zeros((135,len(exr)),np.int16)-128
    for i,w in enumerate(W):np.maximum.at(SQ[i],rev,(w.astype('f')@EX[:,J].astype('f').T).max(0).astype('i2'))
    rows=[];cost=[];labels=[];mins=[];measures=[];seeds=[]
    rng=np.random.default_rng(a.seed)
    pop=np.array([i.bit_count() for i in range(256)],dtype=np.int8)
    padded=M.copy();padded[M<0]=limit
    for k,(XA,XB) in enumerate(zip(A,B)):
        if k in E:
            rows.append(np.empty((0,22),'i2'));cost.append(np.empty(0,'i2'));labels.append(np.empty(0,'i1'));seeds.append(-1);continue
        allowed=~(pos(XA@H.T +hard[k]-64,XB@H.T).any(1)|pos(XA@exr.T +SQ[k]-64,XB@exr.T).any(1))
        p0=XA@OR.T+(Q[k,PC]-64);p1=XB@OR.T
        raw=pos(p0,p1);raw[:,PC==k]=False
        raw=np.packbits(raw,axis=1);raw=np.r_[raw,np.zeros((1,raw.shape[1]),'u1')]
        occup=np.full(len(M),-1,dtype='i2');option=np.flatnonzero(np.r_[allowed,True][padded].all(1))
        for start in range(0,len(option),256):
            ix=option[start:start+256];p0=np.bitwise_or.reduce(raw[padded[ix]],axis=1);occup[ix]=pop[p0].sum(1)
        selected=[];report={}
        for t in range(5):
            u=np.flatnonzero((knd==t)&(occup>=0));price=occup[u]
            if not len(u):continue
            v=np.lexsort((rng.random(len(u)),price));selected.extend(u[v[:a.per_kind]])
            report[t]=[int(price.min()),int((price<=8).sum()),len(u)]
        for k0 in report:mins.append((k,k0,*report[k0]))
        # Always include the actual incumbent, even if a tied catalogue
        # selector would otherwise drop it from the per-kind shortlist.
        here=OR[PC==k];lookup={w:i for i,w in enumerate(key(XA).tolist()) if not XB[i].any()}
        old_ids=np.sort([lookup[w] for w in key(here).tolist()])
        target=np.r_[old_ids,np.full(22-len(old_ids),-1)]
        found=np.flatnonzero((M==target).all(1))
        if not len(found):
            print('non-template incumbent',k,flush=True)
            seeds.append(len(selected));rows.append(np.r_[M[selected],target[None,:]].astype('i2'))
            cost.append(np.r_[occup[selected],0]);labels.append(np.r_[knd[selected],5]);continue
        f=int(found[0]);assert occup[f]==0
        if f not in selected:selected.append(f)
        seeds.append(selected.index(f))
        measures.append(report)
        rows.append(M[selected]);cost.append(occup[selected]);labels.append(knd[selected])
    count=sum(map(len,rows));offset=np.r_[0,np.cumsum(list(map(len,rows)))];np.savez_compressed(a.output,a=A,b=B,menu=np.concatenate(rows),
         prices=np.concatenate(cost),kind=np.concatenate(labels),offset=offset,exact=E,old=OR,old_classes=PC,occup=sizes,
         min_table=np.array(mins),q=Q,exterior=EX,seeds=seeds)
    print(json.dumps(dict(option_shapes=Counter(map(int,knd)),classes=len(W),nonuniform=E.tolist(),selected=count,
                          minimums={t:int(min(x[2] for x in mins if x[1]==t)) for t in range(5)},
                          cheap_shapes={t:int(sum(x[3] for x in mins if x[1]==t)) for t in range(5)})),flush=True)


if __name__=='__main__':main()
