"""Transfer an exact mobile core into all 196,560 Leech body sites."""
import argparse
import json
from pathlib import Path
import subprocess
import numpy as np
from hinge import k


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('scaffold',type=Path);p.add_argument('warped',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--verify',type=Path);p.add_argument('--full',action='store_true');a=p.parse_args()
    D=np.load(a.scaffold);W=np.load(a.warped);m=W['warp_rows'];U=W['floor'][m];V=D['floor'][m];X=np.load(a.stock)['shell'];poles=D['poles']
    a0=k(X);o=np.argsort(a0);q=k(V[:,:24]);j=np.searchsorted(a0[o],q);r=o[j];assert np.array_equal(a0[r],q) and len(np.unique(r))==len(r)
    mask=np.ones(len(X),bool);mask[r]=False;F=np.r_[np.pad(X[mask],((0,0),(0,3))),poles];Z=np.r_[F,U]
    result=dict(count=len(Z),moved=len(m),unchanged=len(F))
    if a.verify:
        f=a.output.with_suffix('.bin')
        with f.open('wb') as b:np.array([len(Z),0 if a.full else len(F)],dtype='<i4').tofile(b);Z.astype('<i4').tofile(b)
        result['proof']=json.loads(subprocess.run([a.verify,f],check=True,capture_output=True,text=True).stdout);f.unlink()
    np.savez_compressed(a.output,removed=r,rays=U,meta=json.dumps(result),warp=W['warp']);print(json.dumps(result),flush=True)


if __name__=='__main__':main()
