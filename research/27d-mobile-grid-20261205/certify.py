"""Write a compact normalized-ray witness and run the integer all-pairs verifier."""
import argparse
import json
from pathlib import Path
import subprocess
import numpy as np


def export(F,R,stock,witness):
    S=stock['shell']
    eq=(F[:,24:]==0).all(1)
    askey=lambda r:np.ascontiguousarray(r,dtype='i2').view('V48').ravel()
    mask=np.isin(askey(S),askey(F[eq,:24]))
    assert np.count_nonzero(mask)==np.count_nonzero(eq)
    keep=np.r_[np.pad(S[mask],((0,0),(0,3))),F[~eq]]
    assert len(keep)==len(F)
    X=np.r_[keep.astype('i4'),R.astype('i4')]
    path=witness.with_suffix('.bin')
    with path.open('wb') as out:
        out.write(np.array([len(X),0],dtype='<i4').tobytes())
        out.write(X.astype('<i4').tobytes())
    return path,dict(omitted=np.flatnonzero(~mask),fixed_off=F[~eq],rays=R,count=len(X))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('input',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('verifier',type=Path)
    parser.add_argument('--scratch',type=Path)
    args=parser.parse_args()
    stock=np.load(args.stock)
    if args.input.is_dir():
        Z=np.load(args.input/'pool.npz')
        j=json.loads((args.input/'solution.json').read_text())
        rows=Z['rays'][j['keep']]
        fixed=np.delete(Z['fixed'],j.get('paid',[]),axis=0)
    else:
        Z=np.load(args.input)
        rows=np.rint(Z['xyz']*10**7).astype('i4')
        fixed=Z['fixed']
    scratch=args.scratch if args.scratch is not None else args.output
    path,data=export(fixed,rows,stock,scratch)
    receipt=subprocess.check_output([str(args.verifier),str(path)],text=True)
    stats=json.loads(receipt)
    assert stats['violations']==0 and stats['count']==int(data['count'])
    np.savez_compressed(args.output,**data)
    print(receipt,end='')


if __name__=='__main__':
    main()
