"""Encode exact rational-plus-surd state guards for the quotient optimizer."""
import argparse
from pathlib import Path
import numpy as np
from menus import pos


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('menus',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    q=np.load(a.menus);A=q['a'];B=q['b'];off=q['offset'];old=q['seeds'];SM=q['menu']
    # Canonicalize equivalent residual points across classes.
    N=len(A);D=np.c_[A.reshape(-1,11),B.reshape(-1,11)]
    V,ix=np.unique(D,axis=0,return_inverse=True);ix=ix.reshape(N,-1)
    K=len(V);labels=np.repeat(np.arange(N),np.diff(off));M=np.where(SM<0,K,ix[labels[:,None],SM])
    PP,QQ=V.astype('f').reshape(-1,2,11).transpose(1,0,2)
    I=(PP@PP.T+2*(QQ@QQ.T)).astype('i2');J=(PP@QQ.T+QQ@PP.T).astype('i2')
    # No operation here can round an integer dot product. The positive test
    # then squares in int64 with signs taken before comparison.
    G1=np.packbits(pos(I-48,J),axis=1,bitorder='little');G2=np.packbits(pos(I-32,J),axis=1,bitorder='little')
    with a.output.open('wb') as f:
        np.array([N,len(M),K,G1.shape[1]],dtype='<i4').tofile(f)
        off.astype('<i4').tofile(f);old.astype('<i4').tofile(f);q['q'].astype('u1').tofile(f)
        M.astype('<i4').tofile(f);G1.tofile(f);G2.tofile(f)
    print('unique ambient residuals',K,'menu states',len(M),'active classes',int((old>=0).sum()),flush=True)


if __name__=='__main__':main()
