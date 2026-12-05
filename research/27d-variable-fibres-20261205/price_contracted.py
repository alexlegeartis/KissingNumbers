"""Price contracted contacts of deleted Leech roots against the paired midpoint stock."""
import argparse
from itertools import product
import json
from pathlib import Path
import numpy as np
from numba import njit

@njit(cache=True)
def score(body,aux,lab,masks,head_masks,angles,direction):
    records=np.empty((len(body),3,5))
    for j in range(len(body)):
        counts=np.zeros((6,26),dtype=np.int32)
        top=np.full(6,-128.)
        for i in range(len(lab)):
            k=lab[i];v=int(body[j,i])
            counts[k,v//8+12]+=1
            if v>top[k]:top[k]=v
        for k in range(6):
            for h in range(24,-1,-1):
                counts[k,h]+=counts[k,h+1]
        scores=np.full(3,10000000.)
        for i in range(len(masks)):
            co=0;bad=0;pk=0.
            for k in range(6):
                co+=counts[k,masks[i,k]]
                pk=max(pk, top[k]*angles[i]+direction[i,k])
            for k in range(len(aux[j])):
                v=angles[i]*aux[j,k]+head_masks[i,k]
                if v>64.0000001:bad+=1
                pk=max(pk,v)
            # Favor either low midpoint toll, low peak or minimal guard debt.
            for k in range(3):
                if k==0: rank=co+bad*3.0+.05*(pk-64)
                elif k==1: rank=pk+np.sqrt(co)*.32+bad*.30
                else: rank=co*.5+bad*6.+.20*(pk-64)
                if rank<scores[k]:
                    scores[k]=rank
                    records[j,k,0]=i;records[j,k,1]=co;records[j,k,2]=bad
                    records[j,k,3]=pk;records[j,k,4]=rank
    return records

def keys(x):
    return np.ascontiguousarray(x,dtype='i2').view(f'V{2*x.shape[1]}').ravel()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--edges',type=Path);p.add_argument('--edge-shell',type=Path)
    p.add_argument('--sample',type=int,default=200000);p.add_argument('--seed',type=int,default=127872)
    p.add_argument('--keep',type=int,default=120)
    a=p.parse_args()
    base=np.load(a.phases)
    x=base['base'];b=np.ascontiguousarray(base['body'].astype('f').T);t=base['tail'].astype('i2')
    h=base['base'][base['guards']]
    shell=base['shell']
    deleted=~np.isin(keys(shell),keys(x[~np.any(x[:,24:]!=0,axis=1),:24]))
    if a.edges:
        shell=np.load(a.edge_shell)['L']
        ed=np.load(a.edges,mmap_mode='r')
    else:
        rng=np.random.default_rng(a.seed)
        sh=np.flatnonzero(deleted)
        trial=rng.choice(sh,min(200,len(sh)),replace=False)
        idx,j=np.where(shell[trial].astype('f')@shell[sh].astype('f').T==64)
        ed=np.unique(np.sort(np.c_[trial[idx],sh[j]],axis=1),axis=0)
    rng=np.random.default_rng(a.seed)
    order=rng.permutation(len(ed))[:a.sample]
    de=~np.isin(keys(shell),keys(x[~np.any(x[:,24:]!=0,axis=1),:24]))
    assert np.all(de[ed[order]])
    ops=np.array(list(product(range(-3,4),repeat=3)),dtype='i2')
    first=np.argmax(ops!=0,axis=1)
    ops=ops[np.any(ops!=0,axis=1)&(ops[np.arange(len(ops)),first]>0)]
    ops=np.unique(ops//np.gcd.reduce(abs(ops),axis=1)[:,None],axis=0)
    uv=ops.astype(float)/np.linalg.norm(ops,axis=1,keepdims=True)
    # Use mostly clean symmetry representatives, with a second short panel
    # of nonintegral directions near the native diagonals.
    uv=uv[(np.square(ops).sum(1)<=11)]
    angles=np.repeat(np.array([1.,.992,.976,.95,.918,.87,.82]),len(uv))
    tails=np.tile(uv,(7,1))*np.sqrt(128-96*angles[:,None]**2)
    s=t[np.arange(len(t)),np.argmax(t!=0,axis=1)]
    c,lab=np.unique(np.where(s[:,None]>0,t,-t),axis=0,return_inverse=True)
    assert len(c)==6
    cross=np.abs(tails@c.T)
    masks=np.clip(np.floor(((64-cross)/angles[:,None]+1.e-7)/8).astype('i2')+13,0,25)
    hg=np.abs(tails@h[:,24:].T)
    # Discard directions that already violate the pure poles. Leave axial
    # guards individually charged.
    hold=~np.any(h[:,:24],axis=1)
    take=~np.any(hg[:,hold]>64+1e-8,axis=1)
    angles,tails,masks,hg,cross=angles[take],tails[take],masks[take],hg[take],cross[take]
    best=[[] for _ in range(3)]
    body_keys=np.sort(keys(b.T.astype('i2')))
    edge_num=0
    for start in range(0,len(order),448):
        e=ed[order[start:start+448]]
        p,q=shell[e[:,0]].astype('i2'),shell[e[:,1]].astype('i2')
        assert np.all((p*q).sum(1)==64)
        new=(p+q)//2
        take=~np.isin(keys(new),body_keys)
        new=new[take];e=e[take]
        if not len(new):continue
        g=new.astype('f')@b
        assert np.all(g%8==0)
        v=(new.astype('f') @ h[:,:24].astype('f').T).astype('i2')
        r=score(g.astype('i2'),v,lab,masks,hg,angles,cross)
        for k in range(3):
            o=np.argsort(r[:,k,4])[:a.keep]
            for i in o:
                best[k].append((float(r[i,k,4]),tuple(new[i]),int(r[i,k,0]),tuple(e[i]),tuple(r[i,k])))
            best[k]=sorted(set(z[:4] for z in best[k]))[:a.keep]
        edge_num+=len(e)
        if start%44800==0:
            print(json.dumps(dict(edges=edge_num,scores=[p[0][0] for p in best])),flush=True)
    found=list(dict.fromkeys(item[1:4] for row in best for item in row))
    nb,option,owner=zip(*found)
    option=np.array(option)
    np.savez_compressed(a.output,body=np.array(nb,dtype='i2'),height=angles[option],
                        tails=tails[option],edge=np.array(owner),score_history=best[0][0][0])
    print(json.dumps(dict(edges=edge_num,selected=len(found),scores=[p[0][0] for p in best])),flush=True)

if __name__=='__main__':main()
