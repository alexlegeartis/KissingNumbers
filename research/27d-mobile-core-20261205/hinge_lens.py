"""Exact box sections left by three disjoint axial A2 hinges."""
import argparse
import json
from math import gcd,isqrt
from pathlib import Path
import numpy as np
from hinge import parts


def ratios(bound):
    unique={}
    for m in range(2,bound+1):
        for n in range(1,m):
            if gcd(m,n)!=1:continue
            p=m*m-2*n*n;q=m*m+2*n*n;s=16*m*n
            if p>0 and 3*p*p>=q*q and 2*p*p<=q*q:unique[(p,s,q)]=(m,n)
    return sorted(unique)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('warp',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--bound',type=int,default=36);a=p.parse_args();D=dict(np.load(a.stock));F,I,J,H,g=parts(D);raw=np.load(a.warp)
    G=np.array(json.loads(str(raw['warp']))['centres']);anti=np.argmin(H@H.T,axis=1);idx=np.r_[G.ravel(),anti[G.ravel()]];h=H[idx];RR=F[g[idx].ravel()][:,J].reshape(len(idx),512,16);a0=np.repeat(np.arange(3),3)
    Y=np.ascontiguousarray(RR.reshape(-1,16).astype('f').T);ans={};couples=ratios(a.bound)
    for d,owner in enumerate(idx):
        R=RR[d];i,j=np.where(np.triu(R@R.T==32,1));B=np.unique((R[i]+R[j])//2,axis=0);n=len(B)
        V=np.empty((n,len(idx)),'i2');
        for c in range(0,n,512):V[c:c+512]=(B[c:c+512].astype('f')@Y).reshape(-1,len(idx),512).max(2).astype('i2')
        z=H[owner]@h.T
        for p,s,q in couples:
            W=q*(64-V.astype('i8'))-p*z;hi=np.stack([W[:,np.flatnonzero(a0==k)].min(1) for k in range(3)],axis=1)
            lo=np.stack([-W[:,9+np.flatnonzero(a0==k)].min(1) for k in range(3)],axis=1)
            normmin=(np.maximum(np.maximum(lo,-hi),0)**2).sum(1);normmax=(np.maximum(abs(lo),abs(hi))**2).sum(1)
            ok=(lo<=hi).all(1)&(normmin<=32*s*s)&(normmax>=32*s*s)
            if ok.any():
                k0=np.flatnonzero(ok);print(json.dumps(dict(owner=int(owner),param=[p,s,q],hits=len(k0),body=B[k0[0]].tolist(),lo=lo[k0[0]].tolist(),hi=hi[k0[0]].tolist())),flush=True)
                ans.setdefault(str([p,s,q]),0);ans[str([p,s,q])]+=len(k0)
        print(json.dumps(dict(owner=int(owner),bodies=n)),flush=True)
    d=dict(palette=len(couples),owners=len(idx),passed=ans);a.output.write_text(json.dumps(d,indent=2)+'\n');print(json.dumps(d),flush=True)


if __name__=='__main__':main()
