"""Build mixed E8/Barnes-Wall auxiliary-axis candidates through exact Hadamard switches."""
import argparse
from itertools import combinations,product
import json
from pathlib import Path
import numpy as np

I=np.array([0,2,4,5,6,10,11,23])
J=np.setdiff1d(np.arange(24),I)

def keys(x):
    return np.ascontiguousarray(x,dtype='i2').view(f'V{2*x.shape[1]}').ravel()

def check(Y,L,r2):
    # Numerator coefficients are tiny and all binary32 intermediate sums are
    # integers within 2**24. Squaring only the positive absolute product gives
    # the exact comparison for normalized directions with integer norms.
    Y=Y.astype('f')
    active=np.arange(len(Y))
    lim=int(np.floor(64*np.sqrt(r2/64)+1e-10))
    assert lim*lim<=64*r2<(lim+1)**2
    for start in range(0,len(L),768):
        z=L[start:start+768].T.copy()
        passed=[]
        for i in range(0,len(active),512):
            ix=active[i:i+512]
            top=np.max(np.abs(Y[ix]@z),axis=1)
            passed.append(ix[top<=lim])
        if not passed:break
        active=np.concatenate(passed)
    return active

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--seed',type=int,default=727)
    a=p.parse_args()
    zz=np.load(a.phases);X=zz['base'];C=zz['body'];T=zz['tail']
    a.output.mkdir(exist_ok=True,parents=True)
    rng=np.random.default_rng(a.seed)
    L=X[~np.any(X[:,24:],axis=1),:24].astype('f')
    L=L[rng.permutation(len(L))]
    H=np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]],dtype='i2')
    for axis in range(3):
        t=np.zeros(3);t[axis]=8
        mask=np.all(X[:,24:]==t,axis=1)
        v=X[mask,:24].astype('i2')
        first=v[np.arange(len(v)),np.argmax(abs(v),axis=1)]
        h=v[first>0]
        assert len(h)==24 and np.array_equal(h@h.T,64*np.eye(24))
        a1=np.any(h[:,I],axis=1);a2=np.any(h[:,J],axis=1)
        assert not np.any(a1&a2) and a1.sum()==8 and a2.sum()==16
        pairs=np.array([i for i in combinations(range(24),2) if a1[i[0]]!=a1[i[1]]])
        y=(h[pairs[:,0],None]+np.array([1,-1])[None,:,None]*h[pairs[:,1],None]).reshape(-1,24)
        two=check(y,L,128)
        four=np.array([i for i in combinations(range(24),4) if 0<a1[list(i)].sum()<4])
        sf=np.array([(1,)+p for p in product([-1,1],repeat=3)],dtype='i2')
        z=np.einsum('tc,acd->atd',sf,h[four])
        y4=z.reshape(-1,24)
        q=check(y4,L,256)
        allow=np.zeros(len(y4),bool);allow[q]=True;allow=allow.reshape(-1,len(sf))
        b4=[]; p4=[]
        for x,s in zip(four,allow):
            for mode in range(2):
                use=sf[np.prod(sf,axis=1)==(-1 if mode else 1)]
                take=np.flatnonzero(np.prod(sf,axis=1)==(-1 if mode else 1))
                if np.all(s[take]):
                    p4.append(x);b4.append(use@h[x])
        h2=np.flatnonzero(np.bincount(two//2,minlength=len(pairs))==2)
        p4=np.array(p4,dtype='i2').reshape(-1,4)
        b4=np.array(b4,dtype='i2').reshape(-1,4,24)
        np.savez_compressed(a.output/f'heads{axis}.npz',base=h,baseindex=np.flatnonzero(mask)[first>0],
                            two=pairs[h2],two_bodies=y.reshape(-1,2,24)[h2],four=p4,four_bodies=b4,
                            all_single_two=y[two],all_single_four=y4[q])
        print(json.dumps(dict(axis=axis,pair_supports=len(pairs),pairs_admitted=len(h2),
                              single_two=len(two),quad_supports=len(four),quads_admitted=len(p4),single_four=len(q))),flush=True)
if __name__=='__main__': main()
