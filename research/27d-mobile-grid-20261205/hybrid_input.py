"""Verify the inherited subset and serialize the mobile splice."""
import argparse
from pathlib import Path
import numpy as np


def keys(A):
    return np.ascontiguousarray(A,dtype='i2').view('V108').ravel()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('parent',type=Path)
    parser.add_argument('splice',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--archive',type=Path)
    args=parser.parse_args()
    stock=np.load(args.stock)['shell']
    parent=np.load(args.parent)
    Z=np.load(args.splice)
    old=np.pad(np.delete(stock,parent['omit'],axis=0),((0,0),(0,3)))
    allowed=np.r_[np.c_[old,np.zeros_like(old)],np.c_[parent['a'],parent['b']]]
    if args.archive:
        X=np.c_[Z['a'],Z['b']]
        keep=np.isin(keys(allowed),keys(X))
        assert np.count_nonzero(keep)==len(X)
        R=Z['rays']
        np.savez_compressed(args.archive,keep=np.flatnonzero(keep),rays=R,count=int(Z['count']))
    else:
        R=Z['rays']
        X=allowed[Z['keep']]
    assert len(X)+len(R)==int(Z['count'])
    assert len(np.unique(keys(X)))==len(X)
    print('field subset',len(X),'rational rays',len(R),flush=True)
    with args.output.open('wb') as out:
        out.write(np.array([len(X),len(R)],dtype='<i4').tobytes())
        out.write(X.astype('<i4').tobytes())
        out.write(R.astype('<i4').tobytes())


if __name__=='__main__':
    main()
