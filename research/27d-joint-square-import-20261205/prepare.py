"""Reconstruct cyclic slots, owners, auxiliary blockers and exact dot interfaces."""
import argparse
from hashlib import sha256
from pathlib import Path
import runpy
import numpy as np

HERE = Path(__file__).resolve().parent
S = runpy.run_path(str(HERE.parent / '27d-square-frame-screen.py'))
atlas = S['atlas']
squares = S['squares']
checked_archive = S['checked_archive']


def cycles(body, owner):
    sq, eq = squares(owner, body)
    lookup = {tuple(b): i for i, b in enumerate(body.tolist())}
    order = np.array([[lookup[tuple(b)] for b in a] for a in sq.tolist()])
    assert np.array_equal(body[order], sq)
    return order, eq


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--donors', type=int, nargs='+', default=[30, 29, 28])
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    with checked_archive('d27_certificate.npz') as z:
        a = z['added_integer']
        ix = z['midpoint_rows']
        B, ix0 = np.unique(a[ix, :24], axis=0, return_index=True)
        owner = z['midpoint_endpoints'][ix0]
        old, old_owner = cycles(B, owner)
        F = a[np.setdiff1d(np.arange(len(a)), ix)]
        o = a[ix[ix0], 24:]
        fixed = np.setdiff1d(np.arange(len(B)), old.ravel())
    assert len(old) == 3248 and len(fixed) == 256 and len(F) == 300
    oldtails = o[old]
    oldrows = B[old]
    source, ends = atlas()
    lookup = {b.tobytes(): i for i,b in enumerate(source)}
    Q = [oldrows]
    E = [old_owner]
    D = [np.full(len(old), 27)]
    for dim in args.donors:
        path, digest, population = S['ARCHIVES'][dim - 28]
        source_path = HERE.parent.parent / 'verifications/improved' / path
        assert sha256(source_path.read_bytes()).hexdigest() == digest
        with np.load(source_path, allow_pickle=False) as z:
            p = z['points'].astype('i2')
        p = p[(p[:, 24:]**2).sum(1) == 32]
        b = np.unique(p[:, :24], axis=0)
        assert len(b) == population
        order, edge = cycles(b, ends[[lookup[r.tobytes()] for r in b]])
        Q.append(b[order])
        E.append(edge)
        D.append(np.full(len(edge), dim))
    body, at = np.unique(np.concatenate(Q, axis=0).reshape(-1, 96), axis=0, return_index=True)
    restore = np.argsort(at)
    print('duplicates',sum(map(len,Q))-len(body),flush=True)
    Q = body[restore].reshape(-1, 4, 24)
    E = np.concatenate(E)[at[restore]]
    D = np.concatenate(D)[at[restore]]
    N = len(Q)
    assert len(np.unique(np.sort(E.reshape(-1, 2), axis=1), axis=0)) == 4*N
    assert not np.isin(E, owner[fixed]).any()
    np.savez_compressed(args.output/'cycles.npz', body=Q, owners=E,
        source=D, oldtails=oldtails, fixed_body=B[fixed], fixed_tail=o[fixed],
        fixed_owner=owner[fixed], aux=F)
    print('catalogue',N,dict(zip(*np.unique(D,return_counts=True))),flush=True)
    # Conflict matrices across cycles. Only positive restrictions from dots
    # above 32 matter for paired norm-squared-32 tails.
    U = Q.reshape(-1,24).astype('f')
    bins = {k:0 for k in range(33,97)}
    total = 0
    with (args.output/'interfaces.bin').open('wb') as out:
        out.write(np.array([N],dtype='<i4').tobytes())
        for s in range(0,N,48):
            t=min(s+48,N)
            G=(U[4*s:4*t]@U.T).astype('i1').reshape(t-s,4,N,4).transpose(0,2,1,3)
            hot=G.max((2,3))>32
            hot &= np.arange(s,t)[:,None]<np.arange(N)
            a,b=np.where(hot)
            x=G[a,b].reshape(-1,16)
            total += len(a)
            for k,v in zip(*np.unique(x[x>32],return_counts=True)):bins[k]+=int(v)
            arr=np.empty(len(a),dtype=[('a','<i4'),('b','<i4'),('g','i1',(16,))])
            arr['a'],arr['b'],arr['g']=a+s,b,x
            out.write(arr.tobytes())
    print('interfaces',total,'individual body dot frequencies',{k:v for k,v in bins.items() if v},flush=True)


if __name__ == '__main__':
    main()
