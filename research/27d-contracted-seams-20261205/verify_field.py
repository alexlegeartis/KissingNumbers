"""Verify literal coordinate exchanges in Q(sqrt(2)) independently of SAT."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from menus import key,pos

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dim27_discrete_20261121'))
from source import load_points


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('witness',type=Path);p.add_argument('--export',type=Path)
    a=p.parse_args();q=np.load(a.witness);X=load_points().astype('i2');A=q['a'].astype('i2');B=q['b'].astype('i2')
    if 'keep' in q.files:
        keep=np.zeros(len(X),bool);keep[q['keep']]=True
        old_fields=key(np.c_[X,np.zeros_like(X)])
        old=np.isin(old_fields,key(np.c_[A,B]));keep|=old
        loc=~np.isin(key(np.c_[A,B]),old_fields);A,B=A[loc],B[loc]
    else:
        keep=~np.isin(key(X),key(q['remove']))
        assert (~keep).sum()==len(q['remove'])
    assert np.all((A.astype('i8')**2+2*B.astype('i8')**2).sum(1)==128)
    assert np.all((A*B).sum(1)==0)
    X0=X[keep];F=X0.astype('f').T;R=A.astype('f');S=B.astype('f')
    for i in range(0,len(A),256):
        j=i+len(R[i:i+256]);u=(R[i:j]@F).astype('i8')-64;v=(S[i:j]@F).astype('i8')
        assert not pos(u,v).any()
    U=(R@R.T+2*(S@S.T)).astype('i8')-64;V=(R@S.T+S@R.T).astype('i8')
    i,j=np.triu_indices(len(A),1);assert not pos(U[i,j],V[i,j]).any()
    print(json.dumps(dict(count=len(A)+len(X0),original_changed=int((~keep).sum()),added=len(A),
                          exact_changed_pairs=len(A)*len(X0)+len(A)*(len(A)-1)//2)),flush=True)
    if a.export:np.savez_compressed(a.export,remove=X[~keep],a=A,b=B)


if __name__=='__main__':main()
