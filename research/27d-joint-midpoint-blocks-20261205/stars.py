"""Check every deleted root for a locally possible five-incidence native star."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import numpy as np
from numba import njit


@njit(cache=True)
def stars(off, partners, mask, comp, inner, dirs, tdot):
    n=len(off)-1
    wins=np.zeros((n,len(dirs),5),dtype=np.int16)-1
    val=np.zeros(n,dtype=np.int16)
    for r in range(n):
        lo,hi=off[r],off[r+1]
        allowed=mask[lo:hi]
        edge=partners[lo:hi]
        pair=comp[lo:hi]
        for s in range(len(dirs)):
            a,b,c,d,e=dirs[s]
            possible=False
            for f in range(hi-lo):
                if allowed[f]&(1<<e):possible=True;break
            if not possible:continue
            for i in range(hi-lo):
                j=pair[i]
                if j<0 or not (allowed[i]&(1<<a) and allowed[j]&(1<<b)):continue
                for k in range(hi-lo):
                    l=pair[k]
                    if l<0 or not (allowed[k]&(1<<c) and allowed[l]&(1<<d)):continue
                    if (inner[edge[i],edge[k]]+4*tdot[a,c]>0 or inner[edge[i],edge[l]]+4*tdot[a,d]>0 or
                            inner[edge[j],edge[k]]+4*tdot[b,c]>0 or inner[edge[j],edge[l]]+4*tdot[b,d]>0):continue
                    for f in range(hi-lo):
                        if not allowed[f]&(1<<e):continue
                        if (inner[edge[i],edge[f]]+4*tdot[a,e]>0 or inner[edge[j],edge[f]]+4*tdot[b,e]>0 or
                                inner[edge[k],edge[f]]+4*tdot[c,e]>0 or inner[edge[l],edge[f]]+4*tdot[d,e]>0):continue
                        wins[r,s]=np.array([edge[i],edge[j],edge[k],edge[l],edge[f]],np.int16)
                        val[r]+=1
                        break
                    if wins[r,s,0]>=0:break
                if wins[r,s,0]>=0:break
    return wins,val


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('stock',type=Path);p.add_argument('head',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--ceiling',type=int)
    a=p.parse_args()
    h=np.load(a.head);s=np.load(a.stock);p0=np.load(a.phases)
    L=p0['shell'][s['units']].astype('i1');P=h['tails'].astype('i2')
    t=P@P.T;sigs=[]
    for k in range(5,13):
        legal=0
        for U in combinations(range(12),k):
            pairs=[(u,v) for u,v in combinations(U,2) if t[u,v]==16]
            if len(set(j for pair in pairs for j in pair))!=2*len(pairs):continue
            legal+=1
            assert k==5 and len(pairs)==2
            fifth,=set(U)-set(pairs[0])-set(pairs[1])
            sigs.append((*pairs[0],*pairs[1],fifth))
        assert legal==(36 if k==5 else 0)
    i,j=h['edges'].T
    if a.ceiling is None:
        m=h['allowed']
    else:
        assert len(P)==12
        m=((h['cost']<=a.ceiling) @ (1<<np.arange(12))).astype('i2')
        take=m>0;i,j,m=i[take],j[take],m[take]
    u,v,m=np.r_[i,j],np.r_[j,i],np.r_[m,m]
    order=np.lexsort((v,u));u,v,m=u[order],v[order],m[order]
    off=np.r_[0,np.cumsum(np.bincount(u,minlength=len(L)))].astype('i4')
    codes=np.ascontiguousarray(L).view('V24').ravel()
    ix=np.argsort(codes);keys=codes[ix];c=np.full(len(v),-1,dtype='i2')
    for r in range(len(L)):
        block=v[off[r]:off[r+1]]
        wants=np.ascontiguousarray(L[r]-L[block]).view('V24').ravel()
        k=np.minimum(len(L)-1,np.searchsorted(keys,wants));w=ix[k]
        keep=keys[k]==wants
        pos=np.minimum(len(block)-1,np.searchsorted(block,w[keep]))
        f=block[pos]==w[keep]
        c[off[r]+np.flatnonzero(keep)[f]]=pos[f]
    inn=np.empty((len(L),len(L)),dtype='i2')
    f=np.ascontiguousarray(L.astype('f').T)
    for j in range(0,len(L),512):inn[j:j+512]=f[:,j:j+512].T@f
    dirs=np.array(sigs,dtype='i2')
    win,val=stars(off,v,m,c,inn,dirs,t)
    print(json.dumps(dict(roots=len(L),allowed_roots=int(np.count_nonzero(val)),patterns=int(val.sum()),
                          hist=np.bincount(val).tolist(),head_body_count=len(i),ceiling=a.ceiling)),flush=True)
    np.savez_compressed(a.output,possibilities=win,root_counts=val,tail_choices=dirs,root_units=s['units'])


if __name__=='__main__':main()
