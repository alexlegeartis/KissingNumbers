"""Reprice transported whole trades without assuming the old removals move with them."""
import argparse
from collections import Counter
from itertools import permutations, product
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dim27_discrete_20261121'))
from fusion import complement_group
from golay import golay24


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('bank',type=Path)
    p.add_argument('output',type=Path);p.add_argument('modules',nargs='+',type=Path)
    p.add_argument('--cost',type=int,default=125)
    a=p.parse_args();z=np.load(a.bank);q=np.load(a.phases)
    O=z['old'];G=q['base'][q['guards']];F=np.r_[O,G];D=z['root'][:,:24];V=z['body'];T=z['tn'];TO=z['owners']
    OO=z['old_owners'];A=np.bincount(OO.ravel());n=len(D);assert np.all(A==4)
    f=np.ascontiguousarray(F.astype('f').T)
    code=golay24().astype('i2');s0=1-2*code
    pp,_=complement_group();tail_forms=list(product(permutations(range(3)),product((-1,1),repeat=3)))
    index=np.argsort(key(D));keys=key(D)[index]
    seen=set();candidates={};counts=Counter();total=0;all_priced=0;min_cost=10000
    for path in a.modules:
        w=np.load(path);m=w['added'];assert np.all(z['den'][m]==1)
        u=np.c_[V[m],T[m]];own=D[TO[m]].reshape(-1,24)
        for perm in pp:
            bs=perm[:24];o=own[:,bs]
            # First owner is a fast exact filter on a sign chart.
            sx=s0[np.isin(key(s0*o[0]),keys)]
            for body_sign in sx:
                nx=o*body_sign;ey=key(nx);h=np.searchsorted(keys,ey);h=np.minimum(h,len(keys)-1)
                if not np.array_equal(keys[h],ey):continue
                ev=index[h].reshape(-1,2)
                body=u[:,bs]*body_sign;C=[];files=[]
                for tail_perm,tail_sign in tail_forms:
                    tls=24+np.array(tail_perm)
                    aa=np.c_[body,u[:,tls]*tail_sign]
                    h=np.sort(key(aa)).tobytes();total+=1
                    if h in seen:continue
                    seen.add(h);C.append(aa);files.append(h)
                if not C:continue
                A0=np.asarray(C,dtype='i2');flat=A0.reshape(-1,27)
                all_priced+=len(A0)
                # The head bank is allowed to lose rows. Equatorial roots need
                # not be priced because the matched owners are all deleted.
                d0=(flat.astype('f')@f).reshape(len(A0),len(u),len(F))
                active=(d0>64).any(1)
                for j,(aa,mask,h) in enumerate(zip(A0,active,files)):
                    bill=int(mask.sum());min_cost=min(min_cost,bill)
                    if bill>a.cost:continue
                    remove=np.flatnonzero(mask);old_drop=remove[remove<len(O)]
                    gone=np.bincount(OO[old_drop].ravel(),minlength=n)==4
                    gone[ev]=False
                    delta=len(aa)+int(gone.sum())-len(remove)
                    counts[delta]+=1
                    if delta>=0:
                        assert np.all((aa.astype('i8')@aa.astype('i8').T)[np.triu_indices(len(aa),1)]<=64)
                        candidates[h]=(F[remove],aa,z['units'][ev],z['units'][gone])
    assert candidates
    RR,UU,OO,PP=zip(*candidates.values())
    hist={str(k):v for k,v in sorted(counts.items())}
    best=max(counts)
    np.savez_compressed(a.output,donor=np.asarray(UU),owners=np.asarray(OO),removed=np.concatenate(RR),
                        lengths=[len(j) for j in RR],restored=np.concatenate(PP),restore_lengths=[len(j) for j in PP])
    print(json.dumps(dict(owner_legal=total,distinct_priced=all_priced,best=best,minimum_cost=min_cost,
                          nonnegative=len(candidates),hist=hist)),flush=True)


if __name__=='__main__':main()
