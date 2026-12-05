"""Complete head-compatible native signed palette on the deleted-root graph."""
import argparse
from pathlib import Path
import numpy as np
from price import bank


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('stock',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    with np.load(a.stock) as s:
        b,edges,old_pos=[s[k] for k in ('body','edges','old_pos')]
    with np.load(a.phases) as z:
        x,guard=[z[k] for k in ('base','guards')]
    X=x[guard];H=[]
    for k in range(3):
        unit=np.zeros(3);unit[k]=8
        plus=X[np.all(X[:,24:]==unit,axis=1),:24]
        minus=X[np.all(X[:,24:]==-unit,axis=1),:24]
        assert len(plus)==48 and np.array_equal(np.unique(plus,axis=0),np.unique(minus,axis=0))
        H.append(plus)
    H=np.concatenate(H).astype('f').T
    P=bank();cap=np.abs(8*P)
    poles=X[(X[:,:24]==0).all(1)]
    assert len(poles)==12 and (P.astype('i8') @ poles[:,24:].astype('i8').T <= 64).all()
    allowed=np.empty(len(b),'i2')
    for k in range(0,len(b),3072):
        L=b[k:k+3072].astype('f')
        hd=64-(L@H).reshape(-1,3,48).max(2)
        allowed[k:k+len(L)]=((hd[:,None,:]>=cap).all(2) @ (1<<np.arange(len(P)))).astype('i2')
    rows=np.flatnonzero(allowed)
    print(len(rows),'allowed bodies;',sum(int(v).bit_count() for v in allowed[rows]),'signed lifts',flush=True)
    np.savez_compressed(a.output,rows=rows,edges=edges[rows],allowed=allowed[rows],tails=P,
                        old_map=np.searchsorted(rows,old_pos))


if __name__=='__main__':main()
