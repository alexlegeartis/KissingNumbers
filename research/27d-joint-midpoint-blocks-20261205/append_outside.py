"""Add priced retained-root chords to an existing owner-block bank."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix,vstack


def key(a):return np.ascontiguousarray(a,dtype='i2').view('V54').ravel()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('bank',type=Path);p.add_argument('outside',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--ceiling',type=int,default=30);a=p.parse_args()
    b=np.load(a.bank);q=np.load(a.outside);O=b['old'];n=len(b['body']);F=np.ascontiguousarray(O.astype('f').T)
    assert np.array_equal(np.sort(key(O)),np.sort(key(q['occupied'])))
    ix=np.flatnonzero(q['cost']<=a.ceiling)
    B=q['body'][ix];T=q['tn'][ix];D=q['den'][ix];ee=q['edges'][ix];V=np.c_[B*D[:,None],T].astype('f')
    g=csr_matrix((np.ones(len(b['data']),'i1'),b['data'],b['ip']),shape=(n,len(O)))
    blocks=[g];counts=[]
    for i in range(0,len(B),320):
        j=slice(i,i+320);c=V[j]@F>64.*D[j,None]
        counts.extend(c.sum(1));blocks.append(csr_matrix(c,dtype='i1'))
    assert np.array_equal(counts,q['cost'][ix])
    g=vstack(blocks,format='csr')
    ii=np.sort(b['units']);j=np.searchsorted(ii,ee[:,0]);assert np.array_equal(ii[j],ee[:,0]);assert np.array_equal(b['units'],ii)
    owner=np.r_[b['owners'],np.c_[j,np.full(len(j),-1,dtype='i2')]]
    data={k:b[k] for k in ('old','old_owners','root','donor_star','old_star','anchor','units')}
    np.savez_compressed(a.output,**data,body=np.r_[b['body'],B],tn=np.r_[b['tn'],T],den=np.r_[b['den'],D],owners=owner,
                        ip=g.indptr,data=g.indices,charge=np.r_[np.full(n,-1,dtype='i4'),ee[:,1]])
    print(json.dumps(dict(old_donors=n,outside=len(B),new_owners=len(np.unique(ee[:,1])),tolls=g.nnz)),flush=True)


if __name__=='__main__':main()
