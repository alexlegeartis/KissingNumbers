"""Reconstruct the contacts constraining arbitrary three-dimensional midpoint phases."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'26-27-coupled-rebuild-20261204'))
from native import load

def source():
    shell,x,_,_=load(27,None)
    m=np.flatnonzero((x[:,24:].astype('i4')**2).sum(1)==32)
    b,z,rep=np.unique(x[m,:24],axis=0,return_index=True,return_inverse=True)
    t=x[m[z],24:]
    assert len(b)==13248 and len(m)==2*len(b)
    assert np.all(np.bincount(rep)==2)
    acc=np.zeros_like(t)
    np.add.at(acc,rep,x[m,24:])
    assert np.all(acc==0)
    e=np.flatnonzero((x[:,24:]!=0).any(1)&~np.isin(np.arange(len(x)),m))
    return shell,x,m,b,t,e

def run(a):
    s,x,mi,b,t,e=source()
    print('midpoint pairs',len(b),'fixed nonmidpoint off-equator',len(e),flush=True)
    q=b.astype('f')
    rows=[];cols=[];cost=[]
    hist=Counter()
    for i in range(0,len(b),256):
        z=q[i:i+256]@q.T
        mask=np.arange(i,i+len(z))[:,None] < np.arange(len(b))
        u,v=np.where((z>32)&mask)
        rows.append(i+u);cols.append(v);cost.append(z[u,v].astype('i2'))
    u,v,d=map(np.concatenate,(rows,cols,cost))
    prev=(t[u]*t[v]).sum(1).astype('i2')
    assert np.all(d+abs(prev)<=64)
    stats=[]
    comp={}
    for s0 in (32,40,48,56):
        ok=d>s0
        g=csr_matrix((np.ones(int(ok.sum()),dtype='i1'),(u[ok],v[ok])),shape=(len(b),len(b)))
        n,c=connected_components(g,directed=False)
        sizes=np.bincount(c)
        r=dict(threshold=s0,edges=int(ok.sum()),components=n,sizes=sorted(Counter(sizes.tolist()).items()),
               biggest=int(sizes.max()))
        print(json.dumps(r),flush=True);stats.append(r)
        comp['comp'+str(s0)]=c
    guards=x[e]
    head=b.astype('i8') @ guards[:,:24].astype('i8').T
    fixed_t=np.unique(np.r_[guards[:,24:],-guards[:,24:]],axis=0)
    print('body pair counts',Counter(d.tolist()),flush=True)
    print('tail projections',fixed_t.tolist(),flush=True)
    np.savez_compressed(a.output,base=x,shell=s,body=b,tail=t,mid=mi,guards=e,i=u,j=v,d=d,oldtail=prev,head=head,**comp)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output',type=Path);run(p.parse_args())
