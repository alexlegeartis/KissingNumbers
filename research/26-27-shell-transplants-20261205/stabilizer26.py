"""Find stabilizers of the integral 26D stock, to move ambient exchange patches."""
import argparse
from itertools import product, permutations
from pathlib import Path
import numpy as np
from fusion import keys, golay24

O=(0,2,4,5,6,10,11,23)
J=np.setdiff1d(np.arange(24),O)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    q=np.load(a.stock)
    x=q['integer']
    assert len(x)==201108
    A=x[192080:]
    missing=q['shell'][~np.isin(keys(q['shell']),keys(x[:192080,:24]))]
    assert len(missing)==4480
    code=golay24()
    sub=code[~np.any(code[:,O],axis=1)]
    assert len(sub)==32
    c=np.zeros(16,dtype=int)
    for row in sub:
        ix=2*c+row[J]
        if len(np.unique(ix))>len(np.unique(c)):
            c=ix
        if len(np.unique(c))==16:
            break
    pins=np.zeros((16,26),dtype=int)
    inv={a:i for a,i in zip(c,J)}
    for shift in range(16):
        pi=np.arange(26);pi[J]=[inv[int(a)^shift] for a in c]
        assert np.array_equal(np.sort(keys(code[:,pi[:24]])),np.sort(keys(code)))
        pins[shift]=pi
    D=np.pad(1-2*code.astype('i2'),((0,0),(0,2)),constant_values=1)
    profiles=[]
    for pi in pins:
        for ps in permutations(range(2)):
            for qs in product([-1,1],repeat=2):
                use=pi.copy();use[24:]=24+np.array(ps)
                Z=D.copy();Z[:,24:]=qs
                if not np.array_equal(pi,np.arange(26)):
                    Z=Z[np.isin(keys(code),keys(sub))]
                profiles.append((use,Z))
    K=set(keys(A).tolist()); M=set(keys(missing).tolist())
    rng=np.random.default_rng(2160)
    ord=rng.permutation(len(A))
    body=rng.permutation(len(missing))
    out=[]
    for pi,S in profiles:
        for ii in ord[:16]:
            key=keys(S*A[ii,pi])
            ok=np.fromiter((k in K for k in key.tolist()),dtype=bool)
            S=S[ok]
            if not len(S):break
        for ii in body[:20]:
            k=keys(S[:,:24]*missing[ii,pi[:24]])
            ok=np.fromiter((v in M for v in k.tolist()),dtype=bool)
            S=S[ok]
            if not len(S):break
        for sg in S:
            if set(keys(A[:,pi]*sg).tolist())!=K:continue
            if set(keys(missing[:,pi[:24]]*sg[:24]).tolist())!=M:continue
            out.append((pi,sg))
    P=np.stack([m[0] for m in out]); S=np.stack([m[1] for m in out])
    np.savez_compressed(a.output,perm=P,sign=S)
    print('full integer stabilizers',len(P), 'different octad signs', len(np.unique(S[:,O],axis=0)),
          'linear actions on complement',len(np.unique(P[:,J],axis=0)),flush=True)

if __name__=='__main__':
    main()
