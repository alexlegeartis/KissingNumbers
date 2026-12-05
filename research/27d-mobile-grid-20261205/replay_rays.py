"""Reconstruct every normalized ray for the independent integer verifier."""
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
    retained=np.delete(stock,Z['omitted'],axis=0)
    rays=np.r_[np.pad(retained,((0,0),(0,3))),Z['fixed_off'],Z['rays']]
    assert len(rays)==int(Z['count'])
    with args.output.open('wb') as out:
        out.write(np.array([len(rays),0],dtype='<i4').tobytes())
        out.write(rays.astype('<i4').tobytes())


if __name__=='__main__':
    main()
