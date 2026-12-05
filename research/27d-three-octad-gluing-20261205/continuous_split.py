"""Exact circle test for all real rotations of an axial two-line split."""
import argparse
from collections import Counter
from itertools import permutations, product
import json
import math
from pathlib import Path
import numpy as np


def weak(a,b,r):
    """Test a + b sqrt(r) <= 0 with Python integers."""
    if r==0 or b==0:
        return a<=0
    if b>0:
        return a<0 and b*b*r<=a*a
    return a<=0 or b*b*r>=a*a


def feasible(profile):
    h=[]
    for q,r,d in profile.tolist():
        R=q*q+r*r
        if d<0 or 2*d*d<R:
            return False,False
        if d*d>=R:
            continue
        a=q**4-6*q*q*r*r+r**4
        b=4*q*r*(q*q-r*r)
        c=2*(2*d*d-R)**2-R**2
        h.append((a,b,c))
    if not h:
        return True,True
    h=list(set(h))
    fortyfive=all(-a<=c for a,b,c in h)
    for a,b,c in h:
        D=a*a+b*b
        k=D-c*c
        assert k>=0 and D>0
        for sign in (-1,1):
            # Circle-line boundary point (c(a,b)+sign sqrt(k)(-b,a))/D.
            if all(weak(c*(p*a+q*b)-r*D,sign*(-p*b+q*a),k) for p,q,r in h):
                return True,fortyfive
    return False,fortyfive


def price(profile):
    counts=Counter()
    for q,r,d in profile.tolist():
        R=q*q+r*r
        if d*d<R:
            a=q**4-6*q*q*r*r+r**4
            b=4*q*r*(q*q-r*r)
            c=2*(2*d*d-R)**2-R**2
            counts[a,b,c]+=1
    best=sum(counts.values())
    angle=0.
    for a,b,c in counts:
        D=a*a+b*b
        k=D-c*c
        assert k>=0 and D>0
        for sign in (-1,1):
            cost=0
            for (p,q,r),n in counts.items():
                if not weak(c*(p*a+q*b)-r*D,sign*(-p*b+q*a),k):
                    cost+=n
                    if cost>=best:
                        break
            if cost<best:
                best=cost
                angle=(math.atan2(c*b+sign*a*math.sqrt(k),c*a-sign*b*math.sqrt(k))
                       %(2*math.pi))/4
    return best,angle


def tail_directions(oblique):
    if not oblique:
        return [(v,1) for v in np.eye(3,dtype='i4')]
    out=[]
    for seed,den in [((1,2,2),3),((0,3,4),5)]:
        rows=set()
        for w in permutations(seed):
            for s in product((-1,1),repeat=3):
                v=tuple(a*b for a,b in zip(w,s))
                if next(a for a in v if a)<0:
                    continue
                rows.add(v)
        out.extend((np.array(v,dtype='i4'),den) for v in sorted(rows))
    return out


def scan(Z,A,cap,oblique):
    W0=Z['centres'].reshape(-1,24)
    F=Z['frames'].reshape(-1,24)
    W=np.repeat(W0,8,axis=0)
    B=A[:,:24].astype('f').T.copy()
    directions=tail_directions(oblique)
    T=[(8*(A[:,24:].astype('i4')@v),den) for v,den in directions]
    screened=np.zeros(3,dtype='i8')
    fit=np.zeros(3,dtype='i8')
    fixed=np.zeros(3,dtype='i8')
    records=[]
    priced=[Counter() for _ in range(3)]
    cheap=[]
    for start in range(0,len(F),128):
        w=W[start:start+128]
        u=F[start:start+128]
        d=64-(w.astype('f')@B).astype('i4')
        q=(u.astype('f')@B).astype('i4')
        ds=2*d*d-q*q
        for k,(r,den) in enumerate(T):
            must=(d<0)|(ds*den*den<r*r)
            bill=must.sum(1)
            still=np.flatnonzero(bill<=cap)
            for x in still:
                chart=(start+x)//(3840*8)
                if bill[x]==0:
                    screened[chart]+=1
                mask=(d[x]**2*den*den<q[x]**2*den*den+r*r)&~must[x]
                profile=np.c_[q[x,mask]*den,r[mask],d[x,mask]*den]
                if cap:
                    cost,angle=price(profile)
                    total=int(bill[x])+cost
                    priced[chart][total]+=1
                    if total<=4:
                        cost0=int(bill[x])+int((np.maximum(np.abs(profile[:,0]),np.abs(profile[:,1]))
                                                >profile[:,2]).sum())
                        cheap.append((int(start+x),k,total,float(angle),cost0))
                if bill[x]:
                    continue
                hit,at45=feasible(profile)
                if hit:
                    fit[chart]+=1
                    fixed[chart]+=at45
                    records.append((int(start+x),k,bool(at45)))
    return dict(total=len(F)*len(directions),quadratic_survivors=screened.tolist(),
                angular_survivors=fit.tolist(),angle45=fixed.tolist(),solutions=records,
                mandatory_cap=cap,price_census=[dict(sorted(k.items())) for k in priced],cheap=cheap)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('parent',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--mandatory-cap',type=int,default=0)
    parser.add_argument('--oblique',action='store_true')
    args=parser.parse_args()
    stock=np.load(args.stock)
    parent=np.load(args.parent)
    if 'a' in parent:
        assert not parent['b'].any()
        A=parent['a']
    else:
        A=parent['added_integer']
        assert len(A)==26796
    results=scan(stock,A,args.mandatory_cap,args.oblique)
    print({k:v for k,v in results.items() if k not in ('solutions','cheap')},flush=True)
    args.output.write_text(json.dumps(results))


if __name__=='__main__':
    main()
