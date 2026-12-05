"""Reduce a large finite paid bank by actual, not projected, blocker prices."""
import argparse
import json
from pathlib import Path
import numpy as np


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path);p.add_argument('bank',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--caps',nargs=3,type=int,default=[12,10,14]);a=p.parse_args()
    z=np.load(a.bank);J=np.load(a.source)['J'];old=z['old'];N=len(z['a']);g=np.zeros(N,bool);g[old]=True
    A=z['a'];i,j=z['i'],z['j'];k=z['kind'];cost=np.zeros(N,'i4')
    # Native rows often replace local structure. Ignore old conflicts inside
    # their own fibre only in this selection filter, never in the solve.
    for u,v in ((i,j),(j,i)):
        w=g[v]&~g[u];u,v=u[w],v[w];keep=(k[u]!=2)|np.any(A[u][:,J]!=A[v][:,J],axis=1)
        cost+=np.bincount(u[keep],minlength=N)
    keep=g|(k==1)
    for p0,t in zip((2,3,4),a.caps):keep|=(k==p0)&(cost<=t)
    k0=np.zeros(N,'i4')-1;k0[keep]=np.arange(keep.sum());u=keep[i]&keep[j]
    print(json.dumps(dict(total=len(A),chosen=int(keep.sum()),counts=np.bincount(k[keep],minlength=5).tolist(),
                          conflicts=int(u.sum()),caps=a.caps)),flush=True)
    np.savez_compressed(a.output,a=A[keep],b=z['b'][keep],kind=k[keep],fixed=z['fixed'],J=J,old=k0[old],
                        i=k0[i[u]],j=k0[j[u]])


if __name__=='__main__':main()
