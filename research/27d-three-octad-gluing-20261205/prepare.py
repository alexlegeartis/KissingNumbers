"""Recover the three disjoint large Leech fibres for a Golay trio."""
import argparse
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'common'))
from leech import build
from golay import golay24


def prepare():
    shell=np.unique(2*build().astype('i2'),axis=0)
    G=golay24()
    I=np.array([0,2,4,5,6,10,11,23])
    octads=G[G.sum(1)==8].astype(bool)
    a=np.unique(octads[~octads[:,I].any(1)],axis=0)[0]
    b=~a
    b[I]=False
    trio=np.array([I,np.flatnonzero(a),np.flatnonzero(b)])
    q=np.array([(shell[:,i]**2).sum(1) for i in trio]).T
    X,F,R=[],[],[]
    for k,i in enumerate(trio):
        j=np.setdiff1d(np.arange(24),i)
        small=[l for l in range(3) if l!=k]
        Ix=np.flatnonzero((q[:,k]==64)&(q[:,small]==32).all(1))
        assert len(Ix)==61440
        ids=shell[Ix][:,j]
        c,g,count=np.unique(ids,axis=0,return_inverse=True,return_counts=True)
        assert len(c)==3840 and np.all(count==16)
        ix=Ix[np.argsort(g,kind='stable')].reshape(-1,16)
        # Match the first vector of each line against its negative.
        v=shell[ix][:,:,i]
        good=v[np.arange(len(v))[:,None],np.arange(16)[None,:],
               np.argmax(v!=0,axis=2)]>0
        assert np.all(good.sum(1)==8)
        f=v[good].reshape(-1,8,8)
        assert np.array_equal(f@f.transpose(0,2,1),np.broadcast_to(64*np.eye(8),(3840,8,8)))
        s=np.zeros((len(c),24),dtype='i2')
        s[:,j]=c
        w=np.zeros((len(c),8,24),dtype='i2')
        w[:,:,i]=f
        X.append(s)
        F.append(w)
        R.append(ix)
    return dict(shell=shell,golay=G,trio=trio,centres=np.array(X),frames=np.array(F),roots=np.array(R))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    stock=prepare()
    print(stock['trio'].tolist(),flush=True)
    np.savez_compressed(a.output,**stock)
