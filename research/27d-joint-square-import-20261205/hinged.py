"""Generate contact squares that share an edge with an incumbent square."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import multiprocessing as mp
import numpy as np
from menus import lines
from signed_pool import pair_caps


def scan(index):
    a,e,s,idx,w,caps,L,R,rootset=BASE
    r,t=s[e[index]]
    d=t-r
    dot=S@np.stack([r,d],axis=1).astype('f')
    u=np.flatnonzero((dot[:,0]==0)&(dot[:,1]==64))
    U=s[u];V=U-d
    v=np.array([idx[x.tobytes()] for x in V],dtype='i4')
    keep=(~rootset[u])&(~rootset[v])
    u,v=u[keep],v[keep]
    U,V=s[u],s[v]
    b=np.stack([(U+t)//2,(U+V)//2,(V+r)//2],axis=1).astype('i2')
    assert np.all((b*b).sum(2)==96)
    g=(b.reshape(-1,24).astype('f')@w).astype('i2').reshape(len(b),3,-1)
    oldtail=a[index,24:]
    options=np.flatnonzero(L@oldtail==0)
    patterns=[]
    for x,z in product(options,repeat=2):
        for y in range(len(L)):
            if L[x]@L[y]==L[z]@L[y]==0:
                patterns.append((x,y,z))
    best=99999;result=[]
    for x in patterns:
        t1=L[list(x)]
        r1=R[list(x)]
        f=np.minimum(caps[list(x)],pair_caps(-t1,a[:,24:],r1,np.zeros(len(a),dtype='i1')))
        bad=(g>f[None,:,:]).any(1)
        n=bad.sum(1)
        if len(n):
            best=min(best,int(n.min()))
        for j in np.flatnonzero(n<=8):
            result.append((index,int(u[j]),int(v[j]),list(map(int,x)),np.flatnonzero(bad[j]).tolist()))
    return len(b),best,result


def main():
    global BASE,S
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('witness',type=Path)
    p.add_argument('stock',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--edges',type=int,default=128)
    p.add_argument('--workers',type=int,default=16)
    a=p.parse_args()
    with np.load(a.witness) as z:
        A=z['a'].astype('i2')
        assert not z['b'].any()
        e=z['owners']
        omit=z['omit']
    a0=A[:len(e)//2]
    with np.load(a.stock) as z:
        s=z['shell'].astype('i2')
    s=s[np.lexsort(s.T[::-1])]
    idx={v.tobytes():i for i,v in enumerate(s)}
    assert np.array_equal(s[e[:,0]]+s[e[:,1]],2*A[:len(e),:24])
    S=s.astype('f')
    rootset=np.zeros(len(s),dtype=bool)
    rootset[omit]=True
    L=lines().astype('i2')*4
    R=((L*L).sum(1)==16).astype('i1')
    cap=pair_caps(L,A[:,24:],R,np.zeros(len(A),dtype='i1'))
    BASE=(A,e,s,idx,A[:,:24].astype('f').T.copy(),cap,L,R,rootset)
    rng=np.random.default_rng(1527)
    edges=list(range(4))+rng.choice(len(a0),size=a.edges-4,replace=False).tolist()
    best=99999;total=0;records=[];hist={}
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for i,k,r in pool.map(scan,edges):
            total+=i;best=min(best,k);records.extend(r);hist[k]=hist.get(k,0)+1
    print('sampled shared edges',len(edges),'fresh-owner squares',total,
          'best exterior losses',best,'cost census',sorted(hist.items()),flush=True)
    import json
    a.output.write_text(json.dumps(dict(total=total,best=best,records=records,hist=hist)))


if __name__=='__main__':
    main()
