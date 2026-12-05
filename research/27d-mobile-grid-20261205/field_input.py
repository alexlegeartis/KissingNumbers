"""Reconstruct the complete quadratic witness for the independent integer verifier."""
import argparse
from pathlib import Path
import numpy as np


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('witness',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    stock=np.load(args.stock)['shell']
    Z=np.load(args.witness)
    retained=np.delete(stock,Z['omit'],axis=0)
    A=np.r_[np.pad(retained,((0,0),(0,3))),Z['a']]
    B=np.r_[np.zeros((len(retained),27),dtype='i2'),Z['b']]
    assert len(A)==int(Z['count']) and A.shape==B.shape and np.abs(A).max()<=32767 and np.abs(B).max()<=32767
    with args.output.open('wb') as out:
        out.write(np.array([len(A)],dtype='<i4').tobytes())
        out.write(np.c_[A,B].astype('<i2').tobytes())


if __name__=='__main__':
    main()
