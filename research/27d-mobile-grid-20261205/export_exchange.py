"""Reconstruct and exactly check a mixed-grid exchange."""
import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np
from pointwise import normalize_stock


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('input',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--solution',default='solution.json')
    args=parser.parse_args()
    stock=np.load(args.stock)['shell']
    if args.input.is_dir():
        Z=np.load(args.input/'pool.npz')
        j=json.loads((args.input/args.solution).read_text())
        old,rad,drop=Z['base_a'],Z['base_b'],Z['drop']
        keep=~np.isin(np.arange(len(old)),j['removed'])
        add=Z['rays'][np.asarray(j['add'],dtype='i4')]
        A=np.r_[old[keep],add]
        B=np.r_[rad[keep],np.zeros_like(add)]
        omit=np.setdiff1d(np.union1d(drop,j['paid']),j['restore']).astype('i4')
        assert len(A)-len(omit)-(len(old)-len(drop))==j['gain']
    else:
        Z=np.load(args.input)
        A,B,omit=normalize_stock(Z,stock)
    count=196560-len(omit)+len(A)
    np.savez_compressed(args.output,a=A,b=B,omit=omit,count=count,
                        owners=np.empty((0,2),dtype='i4'),radicand=2)
    here=Path(__file__).resolve().parents[1]/'26-27-network-fold-20261204'/'verify.py'
    tag=importlib.util.spec_from_file_location('exchange_verify',here)
    v=importlib.util.module_from_spec(tag);tag.loader.exec_module(v)
    v.verify(args.output)


if __name__=='__main__':
    main()
