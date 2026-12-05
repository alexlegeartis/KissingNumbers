"""Find exact locks on moving a light projection with its residual code fixed."""
import argparse
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from fit_grid import setup


def rank_mod(x,p=65521):
    a=x.astype('i8')%p
    rank=0
    for j in range(a.shape[1]):
        active=np.flatnonzero(a[rank:,j])
        if not len(active):
            continue
        k=rank+int(active[0])
        a[[rank,k]]=a[[k,rank]]
        inv=pow(int(a[rank,j]),-1,p)
        a[rank]=(a[rank]*inv)%p
        a[rank+1:]=(a[rank+1:]-a[rank+1:,j,None]*a[rank])%p
        rank+=1
        if rank==len(a):
            break
    return rank


def locks(data):
    F=data['fixed']
    I,J=data['I'],data['J']
    quotient=np.sum(F[:,J].astype('i8')**2,axis=1)==64
    W=F[quotient][:,I]
    H=F[quotient][:,J]
    pool=defaultdict(set)
    for w,h in zip(W.tolist(),H.tolist()):
        pool[tuple(h)].add(tuple(w))
    shared={}
    for h,group in pool.items():
        shared[h]=[x for x in group if tuple(-j for j in x) in group]
    R=data['res']
    tally=Counter()
    for i,(l,r) in enumerate(zip(np.r_[0,np.cumsum(data['counts'])[:-1]],np.cumsum(data['counts']))):
        local=R[l:r]
        g=local@local.T
        assert np.any(g[np.triu_indices(len(local),1)]==0)
        v=np.array([p for q in local for p in shared.get(tuple(q.tolist()),[])],dtype='i2')
        if len(v):
            assert not (v@data['centre'][i]).any()
            # Rank <=15 by orthogonality to the nonzero original center.
            # Rank 15 modulo a prime certifies equality over the reals.
            d=rank_mod(np.unique(v,axis=0))
            tally[(int(data['packet'][i]),d)]+=1
        else:
            tally[(int(data['packet'][i]),0)]+=1
    return tally


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('packets',type=Path)
    parser.add_argument('--ids',nargs='+',type=int,default=(0,7))
    parser.add_argument('--patch',nargs='+',type=int,default=(16,32,64,128,256))
    parser.add_argument('--seed',type=int,default=903)
    parser.add_argument('--cross',action='store_true')
    args=parser.parse_args()
    for n in args.patch:
        data=setup(args.stock,args.packets,args.ids,n,args.seed)
        out=locks(data)
        print(n,'sites per grid', sorted(out.items()),flush=True)
    if args.cross:
        z=setup(args.stock,args.packets,args.ids,256,args.seed)
        assert len(args.ids)==2 and len(z['counts'])==512
        first=int(z['counts'][:256].sum())
        R=z['res'].astype('f')
        G=R[:first]@R[first:].T
        G=np.maximum.reduceat(G,np.r_[0,np.cumsum(z['counts'][:256])[:-1]],axis=0)
        G=np.maximum.reduceat(G,np.r_[0,np.cumsum(z['counts'][256:])[:-1]],axis=1)
        face=(z['centre'][:256]@z['centre'][256:].T)>=32
        lens=(G==64)&face
        matched=maximum_bipartite_matching(csr_matrix(lens),perm_type='column')
        # A matched interface connects the very same unit residual direction.
        # With rho >= 1/sqrt(2) both sides, the two moved centers must have
        # nonpositive dot. They start at <=60 degrees and need >=90 degrees.
        print('same-residual high interfaces',int(lens.sum()),
              'disjoint',int((matched>=0).sum()),flush=True)


if __name__=='__main__':
    main()
