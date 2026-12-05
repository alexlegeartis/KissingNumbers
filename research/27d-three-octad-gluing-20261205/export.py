"""Reconstruct selected sign modules and check their literal Leech owners."""
import argparse
import importlib.util
from pathlib import Path
import numpy as np


def keys(x):
    cols=x.shape[-1]
    return np.ascontiguousarray(x,dtype='i2').view(f'V{2*cols}').ravel()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock',type=Path)
    p.add_argument('bank',type=Path)
    p.add_argument('selected',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--verifier-input',type=Path)
    a=p.parse_args()
    X=np.load(a.stock)['shell']
    Z=np.load(a.bank)
    idx=np.fromstring(a.selected.read_text(),sep=' ',dtype='i4')
    Q,R,H=Z['prototype'][idx],Z['owners'][idx],Z['sign']
    C=Z['count'][Z['source'][idx,2]]
    donors=np.concatenate([(H[:,None,:]*q[None,:k,:]).reshape(-1,27) for q,k in zip(Q,C)])
    donors=np.unique(donors,axis=0)
    owner_points=np.concatenate([(H[:,None,:24]*r[None,:(4 if k==8 else 6),:]).reshape(-1,24)
                                 for r,k in zip(R,C)])
    owner_points=np.unique(owner_points,axis=0)
    drop=np.flatnonzero(np.isin(keys(X),keys(owner_points))).astype('i4')
    assert len(drop)==len(owner_points)
    # A norm-96 body here is the average of two contacting Leech roots
    # subtracted from the stock. Derive and check the literal endpoints.
    B,ix,inv=np.unique(donors[:,:24],axis=0,return_index=True,return_inverse=True)
    loc={row.tobytes():int(i) for i,row in zip(drop,X[drop])}
    endpoints=[]
    U=X[drop].astype('f')
    for s in range(0,len(B),96):
        v=B[s:s+96]
        dot=v.astype('f')@U.T
        for g,k in zip(v,dot):
            ids=np.flatnonzero(k==96)
            pair=[]
            for j in ids:
                u=2*g-X[drop[j]]
                l=loc.get(u.astype('i2').tobytes())
                if l is not None and l>drop[j]:
                    pair.append((int(drop[j]),l))
            assert len(pair)==1
            endpoints.append(pair[0])
    E=np.array(endpoints,dtype='i4')[inv]
    assert np.array_equal(np.unique(E),drop)
    assert np.all((X[E[:,0]]*X[E[:,1]]).sum(1)==64)
    assert np.array_equal(X[E].sum(1),2*donors[:,:24])
    assert len(donors)-len(drop)==int(Z['weight'][idx].sum())
    poles=np.array([[x,y,z] for x in (-8,0,8) for y in (-8,0,8) for z in (-8,0,8)
                    if sum(t!=0 for t in (x,y,z))==2],dtype='i2')
    new=np.r_[donors,np.pad(poles,((0,0),(24,0)))]
    count=196560-len(drop)+len(new)
    chart=Z['source'][idx,0]
    print(count,'exact target; new',len(new),'paid',len(drop),'modules by octad',
          np.bincount(chart,minlength=3).tolist(),flush=True)
    np.savez_compressed(a.output,omit=drop,a=new,b=np.zeros_like(new),owners=E,radicand=2,count=count,
                        modules=Z['source'][idx],sign=H)
    location=Path(__file__).resolve().parents[1]/'26-27-network-fold-20261204'/'verify.py'
    tag=importlib.util.spec_from_file_location('trio_verify',location)
    mod=importlib.util.module_from_spec(tag)
    tag.loader.exec_module(mod)
    mod.verify(a.output)
    if a.verifier_input:
        X=np.r_[np.pad(np.delete(X,drop,axis=0),((0,0),(0,3))),new]
        with a.verifier_input.open('wb') as out:
            out.write(np.array([len(X),0],dtype='<i4').tobytes())
            out.write(X.astype('<i4').tobytes())


if __name__=='__main__':
    main()
