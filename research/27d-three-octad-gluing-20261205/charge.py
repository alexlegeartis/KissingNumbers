"""Price harvested directions and all possible Leech refunds in a single graph."""
import argparse
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from sections import checked_archive, load_points


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('pool',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    base=load_points().astype('i2')
    shell=np.load(args.stock)['shell']
    with checked_archive('d27_certificate.npz') as z:
        drop=z['deleted_leech_indices']
    pool=np.load(args.pool)
    ray=pool['rays']
    n=len(ray)
    edges=list(map(int,pool['block']))
    ptr=list(map(int,pool['ptr']))
    for i in range(0,len(drop),128):
        r=shell[drop[i:i+128]]
        bad=r.astype('f')@base[:,:24].astype('f').T>64
        for row in bad:
            edges.extend(np.flatnonzero(row).tolist())
            ptr.append(len(edges))
    R=np.r_[ray,np.pad(shell[drop],((0,0),(0,3)))]
    graph=csr_matrix((np.ones(len(edges),dtype='i1'),edges,ptr),shape=(len(R),len(base)))
    choice=maximum_bipartite_matching(graph,perm_type='column')
    ok=choice>=0
    x=R[ok].astype('i8')
    y=base[choice[ok]].astype('i8')
    d=(x*y).sum(1)
    assert np.all((d>0)&(d*d>32*(x*x).sum(1)))
    assert np.unique(choice[ok]).size==np.count_nonzero(ok)
    print('harvested rays',n,'Leech refunds',len(drop),'matched',int(ok.sum()),
          'unmatched',int((~ok).sum()),flush=True)
    np.savez_compressed(args.output,rays=R,match=choice,block=edges,ptr=ptr)


if __name__=='__main__':
    main()
