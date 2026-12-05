"""Check whether any minimum-price axial split differs from the original rows."""
import argparse
from collections import Counter
import json
from pathlib import Path
import numpy as np
from continuous_split import weak
from split import roots_index


def nontrivial(profile,budget):
    h=Counter()
    for q,r,d in profile.tolist():
        R=q*q+r*r
        if d*d<R:
            a=q**4-6*q*q*r*r+r**4
            b=4*q*r*(q*q-r*r)
            c=2*(2*d*d-R)**2-R**2
            h[a,b,c]+=1
    if sum(n for (a,b,c),n in h.items() if -a>c)<=budget:
        return True
    for a,b,c in h:
        D=a*a+b*b
        k=D-c*c
        assert k>=0 and D>0
        for sign in (-1,1):
            # Skip precisely (cos(4 theta), sin(4 theta))=(1,0).
            t,u=c*a-D,-sign*b
            if weak(t,u,k) and weak(-t,-u,k):
                continue
            cost=0
            for (p,q,r),n in h.items():
                if not weak(c*(p*a+q*b)-r*D,sign*(-p*b+q*a),k):
                    cost+=n
                    if cost>budget:
                        break
            if cost<=budget:
                return True
    return False


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('pin',type=Path)
    parser.add_argument('pricing',type=Path)
    args=parser.parse_args()
    stock=np.load(args.stock)
    pin=np.load(args.pin)
    price=json.loads(args.pricing.read_text())
    W=np.repeat(stock['centres'].reshape(-1,24),8,axis=0)
    F=stock['frames'].reshape(-1,24)
    E=roots_index(W,F,stock['shell'])
    A=pin['added_integer']
    lut={tuple(r):i for i,r in enumerate(A.tolist())}
    at_tar=0;matches=0
    for i,k,p,_,_ in price['cheap']:
        assert not np.isin(E[i],pin['deleted_leech_indices']).any()
        q=A[:,:24].astype('i4')@F[i]
        r=8*A[:,24+k].astype('i4')
        d=64-A[:,:24].astype('i4')@W[i]
        m=(d<0)|(q*q+r*r>2*d*d)
        keep=(q*q+r*r>d*d)&~m
        at_tar+=nontrivial(np.c_[q[keep],r[keep],d[keep]],p-int(m.sum()))
        for s in (-8,8):
            row=np.r_[W[i],np.zeros(3,dtype='i2')]
            row[24+k]=s
            matches+=int(tuple(row.tolist()) in lut)
    print('minimum-price modules',len(price['cheap']),'unrotated rows already present',matches,
          'modules with a different orientation of the same price',at_tar,flush=True)


if __name__=='__main__':
    main()
