"""Insert variable-size owner simplices into the rewired midpoint network."""
import argparse
from itertools import product
import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix,vstack


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


def cliques(graph,anchors,k):
    out=set()
    for r in anchors:
        adj=np.flatnonzero(graph[r])
        for u in adj:
            u0=adj[adj>u];v0=u0[graph[u,u0]]
            if k==3:
                out.update(tuple(sorted((r,u,v))) for v in v0)
            else:
                for v in v0:
                    x=v0[v0>v];x=x[graph[v,x]]
                    out.update(tuple(sorted((r,u,v,w))) for w in x)
    return np.asarray(sorted(out),dtype='i4')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('bank',type=Path);p.add_argument('stars',type=Path)
    p.add_argument('composed',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--ceiling',type=int,default=22);p.add_argument('--max-cliques',type=int,default=30000)
    p.add_argument('--combined',type=Path)
    a=p.parse_args();q=np.load(a.phases);b=np.load(a.bank);w=np.load(a.composed);s=np.load(a.stars)
    L=b['root'][:,:24];O=b['old'];G=q['base'][q['guards']];P=b['units']
    assert np.array_equal(P,s['root_units'])
    touched=np.isin(P,w['owners']);local=np.flatnonzero(touched|(s['root_counts']>0));Z=L[local]
    graph=Z.astype('f')@Z.astype('f').T==64;anchors=np.flatnonzero(touched[local]);rng=np.random.default_rng(86401)
    F=np.ascontiguousarray(np.r_[O,G].astype('f').T)
    base=csr_matrix((np.ones(len(b['data']),'i1'),b['data'],b['ip']),shape=(len(b['body']),len(O)))
    # Each part has its own common denominator; Cartesian norms are 128.
    Q={3:np.array([np.roll(np.array([16,8,8])*ss,i) for ss in product((-1,1),repeat=3) for i in range(3)]),
       4:np.array(list(product((-16,16),repeat=3)))}
    owner=[];a0=[];data=[];logs=[]
    for k in (3,4):
        C=cliques(graph,anchors,k);total=len(C)
        if total>a.max_cliques:C=C[rng.choice(total,a.max_cliques,replace=False)]
        C=local[C];B=L[C].sum(1).astype('i2');T=Q[k]
        assert np.all((B.astype('i8')**2).sum(1)[:,None]+(T.astype('i8')**2).sum(1)==128*k*k)
        hist=np.zeros(a.ceiling+1,'i8');min_cost=len(O)
        for j in range(0,len(B),48):
            sl=slice(j,j+48);d=B[sl].astype('f')@F[:24]
            # Screen each signed tail by fixed heads and poles before pricing
            # the midpoint blockers. Rejected choices are not a solver bound.
            u,v=np.where((d[:,None,len(O):]+(T.astype('f')@F[24:,len(O):])[None,:,:]<=64*k).all(2))
            if not len(u):continue
            conflict=d[u,:len(O)]+T[v].astype('f')@F[24:,:len(O)]>64*k
            pay=conflict.sum(1);min_cost=min(min_cost,int(pay.min()))
            ok=pay<=a.ceiling;u,v=u[ok],v[ok]
            if not len(u):continue
            nr=np.c_[B[j+u],T[v],np.full(len(u),k)]
            # The numerator of a centroid need not be divisible by k. Store
            # these separately from the contact-only body representation.
            a0.append(nr);owner.append(np.pad(C[j+u],((0,0),(0,4-k)),constant_values=-1));data.append(csr_matrix(conflict[ok],dtype='i1'))
            hist+=np.bincount(pay[ok],minlength=len(hist))
        logs.append(dict(simplex=k,total=total,sampled=len(B),priced=int(hist.sum()),cheapest=min_cost,hist=hist.tolist()))
    print(json.dumps(logs),flush=True)
    if not a0:return
    g=vstack(data,format='csr')
    xyz=np.concatenate(a0).astype('i2');own=np.concatenate(owner)
    np.savez_compressed(a.output,numerators=xyz,owners=own,ip=g.indptr,data=g.indices)
    if a.combined:
        gg=vstack([base,g],format='csr')
        count=len(b['body']);oldies={j:b[j] for j in ('old','old_owners','root','donor_star','old_star','anchor','units')}
        bn=np.r_[b['body']*b['den'][:,None],xyz[:,:24]].astype('i2')
        np.savez_compressed(a.combined,**oldies,body=np.r_[b['body'],xyz[:,:24]//xyz[:,-1,None]],
                            numerators=bn,tn=np.r_[b['tn'],xyz[:,24:27]],den=np.r_[b['den'],xyz[:,-1]],
                            owners=np.r_[np.pad(b['owners'],((0,0),(0,2)),constant_values=-1),own],
                            ip=gg.indptr,data=gg.indices,charge=np.r_[b['charge'],np.full(len(xyz),-1,'i4')],
                            simplex=np.r_[np.zeros(count,bool),np.ones(len(xyz),bool)])


if __name__=='__main__':main()
