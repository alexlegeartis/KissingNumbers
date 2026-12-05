"""Replay a saved integer-ray witness with no optimization dependencies."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from settle import floor


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('scaffold',type=Path);p.add_argument('verifier',type=Path)
    p.add_argument('witness',type=Path,nargs='+');p.add_argument('--changed-only',action='store_true');a=p.parse_args()
    D=dict(np.load(a.scaffold));X=np.load(a.stock)['shell']
    for w in a.witness:
        Z=dict(np.load(w));R=Z['rays'].astype('i4')
        if 'removed' in Z:
            u=np.ones(len(X),bool);u[Z['removed']]=False;F=np.r_[np.pad(X[u],((0,0),(0,3))),D['poles']]
        else:
            F=floor(D,Z);u=np.ones(len(F),bool);u[Z['deleted']]=False;F=F[u]
        N=np.r_[F,R]
        with tempfile.NamedTemporaryFile(suffix='.bin') as h:
            np.array([len(N),len(F) if a.changed_only else 0],dtype='<i4').tofile(h);N.astype('<i4').tofile(h);h.flush()
            out=subprocess.run([a.verifier,h.name],check=True,text=True,capture_output=True)
        print(json.dumps(dict(file=str(w),**json.loads(out.stdout))),flush=True)


if __name__=='__main__':main()
