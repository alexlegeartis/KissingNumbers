"""Exact pointwise mixing of two independently trimmed mobile modules."""
import argparse
import json
from pathlib import Path
import subprocess
import numpy as np
from settle import blocks,floor
from reform import match


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('scaffold',type=Path);p.add_argument('left',type=Path);p.add_argument('right',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--verify',type=Path);a=p.parse_args();D=dict(np.load(a.scaffold));A=dict(np.load(a.left));B=dict(np.load(a.right))
    F=floor(D,A);H=floor(D,B);assert np.array_equal(F,H)
    ia=A['deleted'];ib=B['deleted'];cut=np.union1d(ia,ib);f=np.ones(len(F),dtype=bool);f[cut]=False;core=F[f]
    L=np.r_[A['rays'],F[np.setdiff1d(ib,ia)]];R=np.r_[B['rays'],F[np.setdiff1d(ia,ib)]]
    u,v=blocks(L,R);x,y,m=match(u,v,(len(L),len(R)));P=np.r_[L[x],R[y]]
    d=dict(core=len(core),left=len(L),right=len(R),chosen_left=int(x.sum()),chosen_right=int(y.sum()),union_optimum=len(P),count=len(core)+len(P),matching=m,edges=len(u))
    if a.verify:
        f0=a.output.with_suffix('.bin');Z=np.r_[core,P]
        with f0.open('wb') as f:np.array([len(Z),0],dtype='<i4').tofile(f);Z.astype('<i4').tofile(f)
        q=subprocess.run([a.verify,f0],check=True,text=True,capture_output=True);d['proof']=json.loads(q.stdout);f0.unlink()
    print(json.dumps(d),flush=True);q={k:A[k] for k in ('axes','angles','keep_bw','drop_e8','drop_poles')};np.savez_compressed(a.output,**q,rays=P,deleted=cut,meta=json.dumps(d))


if __name__=='__main__':main()
