"""Prepare paired midpoint stock from the pinned coordinate and recipe archives."""
import argparse
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dim27_discrete_20261121'))
from source import leech_shell,load_points,verify_recipe


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path);a=p.parse_args()
    X=load_points().astype('i2')
    L=2*leech_shell().astype('i2')
    verify_recipe(X,L)
    L=L[np.lexsort(L.T[::-1])]
    t=X[:,24:];norm=(t*t).sum(1)
    mid=np.flatnonzero(norm==32);guard=np.flatnonzero((norm!=0)&(norm!=32))
    B,k,j=np.unique(X[mid,:24],axis=0,return_index=True,return_inverse=True)
    assert len(B)==13248 and len(guard)==300 and np.all(np.bincount(j)==2)
    T=t[mid[k]];s=np.zeros_like(T);np.add.at(s,j,t[mid]);assert not s.any()
    np.savez_compressed(a.output,base=X,shell=L,body=B,tail=T,mid=mid,guards=guard)


if __name__=='__main__':main()
