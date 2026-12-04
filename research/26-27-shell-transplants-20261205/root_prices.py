"""Audit the cost of restoring omitted Leech roots in the two pinned stocks."""
import argparse
from pathlib import Path
import numpy as np
from fusion import keys


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    q=np.load(a.input)
    x=q['integer'];d=x.shape[1]
    shell=np.pad(q['shell'],((0,0),(0,d-24)))
    missing=shell[~np.isin(keys(shell),keys(x))]
    off=np.flatnonzero(np.any(x[:,24:],axis=1))
    A=np.ascontiguousarray(x[off].astype('f').T)
    blocks=[]
    keep=np.ones(len(missing),bool)
    for i in range(0,len(missing),128):
        m=missing[i:i+128]
        dot=m.astype('f')@A
        bad=dot>64
        if d==26:
            keep[i:i+len(m)]=~bad.any(1)
        else:
            assert np.all(np.count_nonzero(bad,axis=1)==4)
            assert np.all(dot[bad]==96)
            assert np.all((x[off[np.where(bad)[1]],24:]**2).sum(1)==32)
            for r in bad:
                blocks.append(off[r])
    if d==26:
        missing=missing[keep]
        assert len(missing)==64
        ar=missing.astype('i8')@q['frac'].astype('i8').T
        blocks=[len(x)+np.flatnonzero(r) for r in ar>64*q['den']]
    assert d==26 or len(missing)==13248
    lengths=np.array([len(row) for row in blocks])
    np.savez_compressed(a.output,missing=missing,indptr=np.r_[0,np.cumsum(lengths)],
                        blockers=np.concatenate(blocks))
    print(d,'missing in the screen',len(missing),'tolls',np.bincount(lengths).tolist())


if __name__=='__main__':
    main()
