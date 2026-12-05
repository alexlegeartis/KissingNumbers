"""Refactor an exact joined module into more freely movable phase templates."""
import argparse
from itertools import permutations
import json
from pathlib import Path
import numpy as np


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('witness',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--axes',type=int,default=3);p.add_argument('--choice',type=int,default=0);a=p.parse_args()
    D=np.load(a.stock);Z=np.load(a.witness);H=D['centre'];I=D['I'];G=Z.get('phase',Z.get('orbit'));sites=Z.get('sites',Z.get('anchors'))
    rows=Z['rays'].astype('f8') if 'rays' in Z.files else Z['xyz'];rows/=np.linalg.norm(rows,axis=1,keepdims=True)
    A=rows.reshape(len(G),-1,27)[0];n=len(A)//(len(sites)*2);assert n*len(sites)*2==len(A)
    singleton=bool(Z.get('singleton',False));r0=Z.get('sizes',np.full(len(sites),2*n));e=np.r_[0,np.cumsum(r0)]
    choices=[]
    for i in permutations(range(8),a.axes):
        jj=np.arange(a.axes);g=(G[:,I[list(i)]]==G[:,24+jj]).all(1);choices.append((-int(g.sum()),i,g))
    opts=sorted(choices,key=lambda a:a[:2]);nn,i,mask=opts[a.choice];GG=G[mask];sites0=[];Q=[];r=[];absent=set(range(len(G)))
    loc={tuple(x):j for j,x in enumerate(H)};group={tuple(x):i for i,x in enumerate(G)}
    while absent:
        k=min(absent);rep=G[k];drop={group[tuple(rep*g)] for g in GG};assert drop<=absent;absent-=drop
        for m,j in enumerate(sites):
            indexes=np.arange(e[m],e[m+1]) if singleton else np.r_[m*n+np.arange(n),(m+len(sites))*n+np.arange(n)]
            x=A[indexes]*rep
            sites0.append(loc[tuple(H[j]*rep[I])]);Q.append(x);r.append(len(x))
    body=np.concatenate(Q);xyz=(body[None,:,:]*GG[:,None,:]).reshape(-1,27)
    assert len(xyz)==len(rows)
    for j in np.take(sites0,[0,len(sites0)-1]):assert sum(np.array_equal(H[j],H[z]*g[I]) for z in sites0 for g in GG)==1
    axes=np.c_[i,np.arange(len(i))].ravel();np.savez_compressed(a.output,anchors=sites0,xyz=xyz,orbit=GG,phase=GG,sizes=r,singleton=True,axes=axes,
                           maxdot=float(Z.get('maxdot',0)),keep_bw=False)
    print(json.dumps(dict(old=len(G),new=len(GG),sites=sites0,mapping=axes.tolist(),counts=r,size=len(xyz),options=int(sum(t[0]==nn for t in opts)))),flush=True)


if __name__=='__main__':main()
