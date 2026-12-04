"""Verify every final pair, and validate the exchanges against the pinned parents."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dim27-31-joint-refills'))
from verify_geometry import verify


def filehash(path): return hashlib.sha256(path.read_bytes()).hexdigest()


def point_hash(x):
    z=np.ascontiguousarray(x[np.lexsort(x.T[::-1])],dtype='<i2')
    return hashlib.sha256(z.tobytes()).hexdigest()


def keys(x):
    return np.ascontiguousarray(x,dtype='<i2').view(f'V{2*x.shape[1]}').ravel()


def check(r,precision):
    path,ex=HERE/r['coordinates'],HERE/r['exchange']
    assert filehash(path)==r['coordinate_file_sha256'] and filehash(ex)==r['exchange_sha256']
    with np.load(path,allow_pickle=False) as a, np.load(ex,allow_pickle=False) as b:
        x=a['points']; add,remove=b['added'],b['removed']
    d,n=r['dimension'],r['count']; assert x.shape==(n,d) and point_hash(x)==r['coordinate_set_sha256']
    assert add.shape==(r['inserted'],d) and remove.shape==(r['removed'],d)
    ak,rk,xk=keys(add),keys(remove),keys(x)
    assert len(np.unique(ak))==len(add) and len(np.unique(rk))==len(remove)
    assert np.isin(ak,xk).all() and not np.isin(rk,xk).any()
    keep=~np.isin(xk,ak)
    parent=np.r_[x[keep],remove]
    assert len(parent)==r['parent_count'] and point_hash(parent)==r['parent_set_sha256']
    # Second arithmetic path on every pair involving a changed point.
    b=x.astype('i8').T;a=add.astype('i8')
    for off in range(0,len(a),96):
        q=a[off:off+96]; pr=q@b
        same=keys(q)[:,None]==xk
        assert np.all(pr[~same]<=64) and np.all(pr[same]==128)
    out=verify(path,precision)
    assert out['points']==n and out['dimension']==d
    out.update(parent_count=r['parent_count'],gain=r['gain'],inserted=len(add),removed=len(remove),
               direct_changed_point_pairs_checked=len(add)*(n-len(add))+len(add)*(len(add)-1)//2)
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dimension',type=int,choices=(29,30,31));p.add_argument('--precision',type=int,choices=(32,64),default=32)
    p.add_argument('--report',type=Path);a=p.parse_args()
    rec=[]
    for r in json.loads((HERE/'manifest.json').read_text())['records']:
        if a.dimension and a.dimension!=r['dimension']:continue
        q=check(r,a.precision);rec.append(q);print(json.dumps(q),flush=True)
    if a.report:a.report.write_text(json.dumps(rec,indent=2)+'\n')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
