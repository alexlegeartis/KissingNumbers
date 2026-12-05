"""Reprice the full donor pool after an exact midpoint block switch."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix,hstack,vstack


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('bank',type=Path);p.add_argument('output',type=Path);p.add_argument('witness',type=Path)
    p.add_argument('switches',nargs='+',type=Path)
    p.add_argument('--literal',action='store_true')
    a=p.parse_args();z=np.load(a.bank)
    v,t,d,old,own,oo=[z[k] for k in ('body','tn','den','old','owners','old_owners')]
    sd,so=[z[k] for k in ('donor_star','old_star')]
    q=[np.load(f) for f in a.switches]
    if a.literal:
        def keys(A):return np.ascontiguousarray(A,dtype='i2').view('V54').ravel()
        rem=np.concatenate([w['remove'] for w in q]);add=np.concatenate([w['add'] for w in q])
        remove=np.flatnonzero(np.isin(keys(old),keys(rem)))
        accept=np.flatnonzero((d==1)&np.isin(keys(np.c_[v,t]),keys(add)))
        assert len(remove)==len(rem) and len(accept)==len(add)
    else:
        accept=np.unique(np.concatenate([w['added'] for w in q]));remove=np.unique(np.concatenate([w['removed'] for w in q]))
    assert len(accept)==len(remove) and np.all(d[accept]==1)
    B=np.c_[v[accept],t[accept]].astype('i2')
    k=np.ones(len(old),bool);k[remove]=False
    g=csr_matrix((np.ones(len(z['data']),'i1'),z['data'],z['ip']),shape=(len(v),len(old)))
    assert not g[accept][:,k].nnz and np.all((B@B.T)[np.triu_indices(len(B),1)]<=64)
    keep=np.ones(len(v),bool);keep[accept]=False
    # Terms are all integers small enough for exact binary32 dot products.
    y=np.c_[v.astype('i2')*d[:,None],t].astype('f')
    new_g=csr_matrix(y@B.astype('f').T>64*d[:,None])
    back_g=csr_matrix(old[remove]@B.T>64)
    g2=vstack([hstack([g[keep][:,k],new_g[keep]],format='csr'),
               hstack([csr_matrix((len(remove),k.sum()),dtype='i1'),back_g],format='csr')],format='csr')
    old2=np.r_[old[k],B]
    oo2=np.r_[oo[k],own[accept]]
    assert np.all(np.bincount(oo2.ravel())==4)
    # Reindex stars regardless of which side a point has moved to.
    m_do=np.full(len(v),-1,dtype='i4');m_od=np.full(len(old),-1,dtype='i4')
    m_dd=m_do.copy();m_oo=m_od.copy()
    m_do[accept]=k.sum()+np.arange(len(accept));m_od[remove]=keep.sum()+np.arange(len(remove))
    m_dd[keep]=np.arange(keep.sum());m_oo[k]=np.arange(k.sum())
    assert np.all((sd>=0)^(so>=0))
    d2=np.where(sd>=0,m_dd[sd],m_od[so]);o2=np.where(so>=0,m_oo[so],m_do[sd])
    np.savez_compressed(a.output,body=np.r_[v[keep],old[remove,:24]].astype('i1'),tn=np.r_[t[keep],old[remove,24:]],
        den=np.r_[d[keep],np.ones(len(remove),'i2')],owners=np.r_[own[keep],oo[remove]],data=g2.indices,ip=g2.indptr,
        old=old2,old_owners=oo2,root=z['root'],donor_star=d2,old_star=o2,anchor=z['anchor'],units=z['units'])
    np.savez_compressed(a.witness,remove=old[remove],add=B,owners=z['units'][own[accept]])
    print(json.dumps(dict(exchange=len(accept),donors=g2.shape[0],edges=g2.nnz,
                          incumbent_rows=len(old2),cheap=int((np.diff(g2.indptr)<=10).sum()),
                          cheapest=int(np.diff(g2.indptr).min()))),flush=True)


if __name__=='__main__':main()
