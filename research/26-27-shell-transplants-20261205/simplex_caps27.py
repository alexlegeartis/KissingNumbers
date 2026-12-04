"""Replace 48-point axial orthoplexes by 49/50-point simplex-based caps."""
import argparse
import json
from pathlib import Path
import numpy as np


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('folder',type=Path)
    p.add_argument('--seed',type=int,default=5);p.add_argument('--draws',type=int,default=36)
    a=p.parse_args()
    X=np.load(a.input)['integer'];A=X.astype('f')/np.sqrt(128)
    rng=np.random.default_rng(a.seed+28825)
    a.folder.mkdir(exist_ok=True,parents=True)
    records=[]
    for axis in range(3):
        for sign in (-1,1):
            t=np.zeros(3);t[axis]=sign*8
            paid=np.flatnonzero(np.all(X[:,24:]==t,axis=1))
            rows=X[paid,:24]
            first=rows[np.arange(len(rows)),np.argmax(abs(rows),axis=1)]>0
            basis=rows[first].astype(float)/8
            assert len(paid)==48 and np.allclose(basis@basis.T,np.eye(24),rtol=0,atol=1e-14)
            keep=np.ones(len(X),bool);keep[paid]=False
            F=np.ascontiguousarray(A[keep].T,dtype='f')
            if a.seed%3==2:
                how=20
            else:
                how=24
            posts=[]
            for rep in range(a.draws):
                subset=rng.choice(24,how,replace=False)
                q=basis.copy()
                phase=rng.choice([-1,1],how)
                q[subset]*=phase[:,None]
                v=(q[subset].sum(0))/np.sqrt(how)
                q[subset]=(q[subset]-(1-1/np.sqrt(how+1))*v/np.sqrt(how))*np.sqrt((how+1)/how)
                y=np.r_[q,-q,v[None,:]]
                peak=(how-2)/(2*(how-1))
                if rep%4==0:
                    peak-=.01
                y*=np.sqrt(1-peak)
                new=np.c_[y,np.repeat((t/8*np.sqrt(peak))[None,:],len(y),axis=0)]
                dd=new.astype('f')@F
                excess=np.maximum(dd-.5,0)
                bad=np.flatnonzero(np.any(excess>2e-6,axis=0))
                toll=len(bad)
                score=float(dd.max())+.00023*toll+float(np.sum(excess**2))*.04
                posts.append((score,rep,new,np.flatnonzero(keep)[bad],toll,float(dd.max())))
            for rank in range(2):
                result=sorted(posts,key=lambda x:x[0])[rank]
                score,rep,new,release,toll,maxdot=result
                # Preserve all paid old rows as variables, except the 48
                # replaced by the 49-row cap. Move worst exterior guards too.
                np.savez_compressed(a.folder/f'{axis}_{sign}_{rank}.npz',new=new,drop=paid,release=release)
                print(json.dumps(dict(axis=axis,sign=sign,rank=rank,trial=rep,price=toll,peak=maxdot)),flush=True)

if __name__=='__main__':
    main()
