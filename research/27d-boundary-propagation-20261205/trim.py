"""Keep the most rows in a near fit by dropping entire signed phase orbits."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import Bounds,LinearConstraint,milp
from scipy.sparse import coo_matrix


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('fit',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    s=np.load(a.stock);z=np.load(a.fit);F=s['floor'];B=bool(z['keep_bw']);G=z['orbit'];nG=len(G)
    if B:F=np.r_[F,s['bw']]
    R=z['xyz'].reshape(nG,-1,27)[0];n=len(R);W=np.ascontiguousarray((F/np.sqrt(128)).T);E=(R@W).max(1);m=.5-4e-9
    score=(R[None,:,:]*G[:,None,:])@R.T;score[0,np.arange(n),np.arange(n)]=-2
    peak=score.max(0);must=(E>m)|(peak.diagonal()>m);i,j=np.where(np.triu(peak>m,1)&~must[:,None]&~must[None,:]);rows=np.arange(len(i))
    M=coo_matrix((np.ones(len(i)*2),(np.r_[rows,rows],np.r_[i,j])),shape=(len(i),n)).tocsc()
    sol=milp(np.ones(n),integrality=np.ones(n),bounds=Bounds(must.astype('f'),np.ones(n)),constraints=LinearConstraint(M,np.ones(len(i)),np.full(len(i),np.inf)),options={'time_limit':30.})
    assert sol.success
    keep=sol.x<.5
    if not keep.any():
        print(json.dumps(dict(old=n*nG,new=0,forced=int(must.sum()),cover=int(sol.fun)-int(must.sum()))),flush=True);return
    out=(R[keep][None,:,:]*G[:,None,:]).reshape(-1,27);pp=peak[np.ix_(keep,keep)];v=float(max(pp.max(),E[keep].max()))
    I=s['I'];L=np.round(out[:,I]/np.linalg.norm(out[:,I],axis=1,keepdims=True),9);_,w=np.unique(L,axis=0,return_counts=True)
    print(json.dumps(dict(old=n*nG,new=len(out),anchor_sites=len(w),min_rows=int(w.min()),max_rows=int(w.max()),forced=int(must.sum()),cover=int(sol.fun)-int(must.sum()),peak=v)),flush=True)
    np.savez_compressed(a.output,xyz=out,anchors=z['anchors'],orbit=G,keep_bw=B,maxdot=v)


if __name__=='__main__':main()
