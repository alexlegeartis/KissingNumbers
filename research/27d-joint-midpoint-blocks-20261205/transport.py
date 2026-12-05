"""Transport successful 16-lift blocks through Leech and tail symmetries."""
import argparse
from itertools import permutations, product
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dim27_discrete_20261121'))
from fusion import complement_group


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('bank',type=Path);p.add_argument('output',type=Path)
    p.add_argument('modules',nargs='+',type=Path)
    a=p.parse_args();z=np.load(a.bank);q=np.load(a.phases)
    O=z['old'];G=q['base'][q['guards']];F=np.r_[O,G];D=z['root'][:,:24];V=z['body'];T=z['tn'];TO=z['owners']
    lookup={w:i for i,w in enumerate(key(O).tolist())}
    rlookup={w:i for i,w in enumerate(key(D).tolist())}
    modules=[]
    for path in a.modules:
        w=np.load(path)
        if 'owners' in w.files:
            u=z['units'];j=np.searchsorted(u,w['owners']);assert np.array_equal(u[j],w['owners'])
            modules.append((w['remove'],w['add'],D[j]))
        else:
            m=w['added'];r=w['removed']
            assert len(w['restored'])==0 and len(r)==len(m)==16 and np.all(z['den'][m]==1)
            modules.append((O[r],np.c_[V[m],T[m]],D[TO[m]]))
    pp,ss=complement_group();s0=np.r_[ss[:,:24],-ss[:,:24]]
    tail_forms=list(product(permutations(range(3)),product((-1,1),repeat=3)))
    module_rows={};tested=0;owner_legal=0;removed_legal=0
    F32=np.ascontiguousarray(F.astype('f').T)
    for r,u,own in modules:
        for perm in pp:
            bs=perm[:24]
            for body_sign in s0:
                nx=own[:,:,bs]*body_sign
                ev=[rlookup.get(k,-1) for k in key(nx.reshape(-1,24)).tolist()]
                tested+=len(tail_forms)
                if min(ev)<0:continue
                ev=np.array(ev,'i2').reshape(-1,2)
                owner_legal+=len(tail_forms)
                body_r=r[:,bs]*body_sign;body_u=u[:,bs]*body_sign
                for tail_perm,tail_sign in tail_forms:
                    tls=24+np.array(tail_perm)
                    rr=np.c_[body_r,r[:,tls]*tail_sign]
                    ri=[lookup.get(k,-1) for k in key(rr).tolist()]
                    if min(ri)<0:continue
                    removed_legal+=1
                    aa=np.c_[body_u,u[:,tls]*tail_sign]
                    h=np.sort(key(aa)).tobytes()+np.sort(ri).astype('i4').tobytes()
                    if h in module_rows:continue
                    C=aa.astype('f')@F32>64
                    C[:,ri]=False
                    if not C.any():module_rows[h]=(np.sort(ri),aa,ev)
    ri,U,own=map(np.asarray,zip(*module_rows.values()))
    ua,j,iv=np.unique(U.reshape(-1,27),axis=0,return_index=True,return_inverse=True)
    owners=own.reshape(-1,2)[j]
    F=ua.astype('f')@F32;C=F>64
    assert not C[:,len(O):].any()
    assert np.all(F.max(1)<=128)
    np.savez_compressed(a.output,donor=ua,owners=owners,starts=iv.reshape(-1,16),removals=ri,
                        edge=np.where(C[:,:len(O)]),old=O,old_owners=z['old_owners'],units=z['units'])
    print(json.dumps(dict(transforms=tested,deleted_owners=owner_legal,deleted_and_removals=removed_legal,
                          modules=len(U),donors=len(ua),old_tolls=int(C[:,:len(O)].sum()))),flush=True)


if __name__=='__main__':main()
