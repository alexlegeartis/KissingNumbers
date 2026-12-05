"""Exact four-dimensional polar strip certificates for all Leech ray profiles."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import numpy as np


def det3(a):
    return (a[...,0,0]*(a[...,1,1]*a[...,2,2]-a[...,1,2]*a[...,2,1])
           -a[...,0,1]*(a[...,1,0]*a[...,2,2]-a[...,1,2]*a[...,2,0])
           +a[...,0,2]*(a[...,1,0]*a[...,2,1]-a[...,1,1]*a[...,2,0]))


def det(a):
    return sum((-1)**i*a[...,0,i]*det3(a[...,1:,[j for j in range(4) if j!=i]]) for i in range(4))


def run(z,full=False):
    T=z['tails'];N=len(T);cuts=np.array(list(combinations(range(N+2),4)));base=np.r_[np.full(N,64),0,8 if full else 7];B=base[cuts]
    result=[]
    for pp in z['profile']:
        A=np.r_[np.c_[pp,T],np.array([[-1,0,0,0],[8,0,0,0]])].astype('i8');D=A[cuts];d=det(D)
        num=[]
        for i in range(4):
            X=D.copy();X[:,:,i]=B;num.append(det(X))
        u=np.array(num).T;(dummy,)=np.where(d!=0);u=u[dummy];d=d[dummy];u*=np.sign(d)[:,None];d=abs(d)
        mask=(u@A.T<=d[:,None]*base).all(1);u,d=u[mask],d[mask]
        v=128*u[:,0]**2+(u[:,1:]**2).sum(1);rel=v-128*d*d
        p=np.flatnonzero(rel>=0)
        result.append(dict(vertices=len(d),present_compatible=bool((pp<=64).all()),nonnegative=len(p),positive=int((rel>0).sum()),equator=int((u[p,0]==0).sum()),
                           nonzero_bad=int((u[p,0]!=0).sum()),other_equality=int(((rel[p]==0)&((u[p,0]!=d[p])|(u[p,1:]!=0).any(1))).sum())))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('profile',type=Path);p.add_argument('output',type=Path);p.add_argument('--full',action='store_true')
    a=p.parse_args();rows=run(np.load(a.profile),a.full);extra=[q for q in rows if not q['present_compatible']];total=dict(profiles=len(rows),vertices=sum(q['vertices'] for q in rows),
              above=sum(q['positive'] for q in rows),nonzero_bad=sum(q['nonzero_bad'] for q in rows),equality=sum(q['nonnegative']-q['positive'] for q in rows))
    total.update(absent_profiles=len(extra),absent_vertices_norm_at_least_128=sum(q['nonnegative'] for q in extra),
                 other_equality=sum(q['other_equality'] for q in rows))
    print(json.dumps(total),flush=True);a.output.write_text(json.dumps(dict(**total,table=rows),indent=2)+'\n')


if __name__=='__main__':main()
