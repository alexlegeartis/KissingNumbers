#!/usr/bin/env python3
"""Check all changed classes and all tail geometry in dimensions 49 to 59."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import isqrt
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
GRAM = '8a364cd5ba8f8b9cf617b678463627b05fd83341fad216eff9c4d5b2354dfae8'
BASELINE = '7e645dc99ebcc52e7a8d731ea13723878093991eb8e61797a565c6590d1ba8ce'
SHELL = 52_416_000
if not __debug__:
    raise SystemExit('Run with assertions enabled.')


def integers(a, limit):
    assert a.dtype.kind == 'i' and (not a.size or (-limit <= a.min() and a.max() <= limit))
    return a.astype(np.int64)


def keys(a):
    assert a.ndim == 2 and a.shape[1] == 48
    assert not a.size or (-127 <= a.min() and a.max() <= 127)
    return np.ascontiguousarray(a, dtype='i1').view('V48').ravel()


def check_heads(x, g):
    assert x.ndim == 2 and x.shape[1] == 48
    assert np.all(((x @ g)*x).sum(1) == 6)


def check_local(x, g):
    check_heads(x, g)
    y = x @ g
    # Every partial sum is integral and smaller than 2^24, even in binary32.
    assert 48 * int(abs(x).max()) * int(abs(y).max()) < 2**24
    a, b = x.astype('f4'), y.astype('f4')
    for i in range(0, len(x), 512):
        p = a[i:i+512] @ b[i:].T
        np.fill_diagonal(p, 0)
        assert p.max() <= 2


def rank(rows):
    basis = {}
    for row in rows.tolist():
        v = list(map(F, row))
        for j in sorted(basis):
            if v[j]:
                v = [a-v[j]*b for a,b in zip(v,basis[j])]
        j = next((i for i,b in enumerate(v) if b), None)
        if j is not None:
            basis[j] = [a/v[j] for a in v]
    return len(basis)


def abs_quadratic(p, q, r, cap):
    # Check |p+q sqrt(r)| <= cap by squaring only nonnegative quantities.
    for sign in (-1,1):
        a,b = cap-sign*p, sign*q
        if b >= 0:
            assert a >= 0 and b*b*r <= a*a
        elif a < 0:
            assert b*b*r >= a*a


def signed_sum(i, u, j, v):
    # i sqrt(u) + j sqrt(v) <= 1, u,v nonnegative rationals.
    if i <= 0 and j <= 0:
        return
    a,b = i*i*u, j*j*v
    if i >= 0 and j >= 0:
        assert 1-a-b >= 0 and (1-a-b)**2 >= 4*a*b
    else:
        if i < 0:
            a,b = b,a
        assert a <= 1+b or (a-1-b)**2 <= 4*b


def upper_sqrt(f):
    scale = 1 << 60
    k = isqrt(f.numerator*scale**2//f.denominator)
    return F(k + (k*k*f.denominator < f.numerator*scale**2), scale)


def mixed_extra(a, b, norm, r, p, q):
    # Twice the product with an ordinary split, using raw head product <= 3.
    u = a*F(3,4)
    if not q or not r:
        signed_sum(1,u,abs(p),b/norm)
    else:
        # An outward rational bound on |p+q sqrt(r)|. Only strict cases use it.
        s = upper_sqrt(F(r))
        hi = abs(p+q*s) + F(abs(q),1<<60)
        assert upper_sqrt(u)+hi*upper_sqrt(b/norm) <= 1


def tail(d, z, g):
    if d <= 53:
        t = integers(z['tail_lines'], 10)
        m = integers(z['tail_metric'], 10)
        assert m.shape == (d-48,d-48)
        assert np.array_equal(m, m.T)
        # Identity, [2] or the A2 Gram matrix.
        assert np.array_equal(m,np.eye(len(m),dtype=int)) or m.tolist() in ([[2]],[[2,1],[1,2]])
        gram = t @ m @ t.T
        assert (np.diag(gram)==2).all()
        np.fill_diagonal(gram,0)
        assert abs(gram).max() <= 1
        return len(t), 2*len(t), 0, np.empty((0,48),dtype='i8'), 0

    w = integers(z['w'], 3)
    a, b = (integers(z[k], 20) for k in ('a','b'))
    n,r = int(z['n']),int(z['r'])
    assert n in (4,8,36,144) and r in (0,2) and (r or not b.any())
    assert w.ndim==1 and (w>0).all() and len(w)<=11
    assert a.shape==b.shape==(len(z['lines']),len(w))
    assert np.array_equal(z['lines'],np.arange(len(a)))
    # Unit tails (a + sqrt(r)b)/sqrt(n) in the metric diag(w).
    P = (a*w)@a.T + r*((b*w)@b.T)
    Q = (a*w)@b.T + (b*w)@a.T
    assert np.all(P.diagonal()==n) and not Q.diagonal().any()
    np.fill_diagonal(P,0)
    for p,q in set(zip(P.ravel().tolist(),Q.ravel().tolist())):
        abs_quadratic(p,q,r,n//2)

    pure = integers(z['pure'],100)
    assert pure.shape[1]==len(w)
    pg = (pure*w) @ pure.T
    norms = pg.diagonal().copy()
    assert (norms>0).all()
    np.fill_diagonal(pg,0)
    assert (4*np.maximum(pg,0)**2 <= np.outer(norms,norms)).all()
    spans = [a,b,pure]
    reserved = integers(z['reserved'],100)
    retired = integers(z['retired'],100)
    check_heads(reserved,g)
    check_heads(retired,g)
    excluded = set(map(tuple,reserved))
    lost = set(map(tuple,retired))
    assert len(lost)==len(retired) and lost <= excluded
    groups = []
    for name in ('minuscule','tetrahedral','cube','weighted'):
        if name+'_head' not in z:
            continue
        h = integers(z[name+'_head'],100)
        t = integers(z[name+'_z'],10000)
        assert t.shape==(len(h),len(w))
        check_heads(h,g)
        assert set(map(tuple,h)) <= excluded
        spans.append(t)
        B = F(*map(int,z[name+'_b']))
        norm = (t*t*w).sum(1)
        assert len(set(norm))==1
        A = 1-B*int(norm[0])
        assert A>0 and B>0
        if name+'_a' in z:
            assert A==F(*map(int,z[name+'_a']))
        # A distinct equatorial head costs <= sqrt(A)/2.
        if A>F(1,4):
            assert set(map(tuple,h)) <= lost
        # Exceptional vs ordinary mixed. The head product is at most 3
        # because all extra heads are reserved against ordinary ownership.
        p,q = (t*w)@a.T, (t*w)@b.T
        for u,v in set(zip(p.ravel().tolist(),q.ravel().tolist())):
            mixed_extra(A,B,n,r,u,v)
        # Exceptional vs pure. Reduce each column to its largest positive product.
        top = ((t*w)@pure.T).max(0)
        for s,l in zip(top.tolist(),norms.tolist()):
            assert s<=0 or 4*B*s*s<=l
        groups.append((h,t,A,B))

    for (h,t,A,B),(k,u,C,D) in combinations_with_replacement(groups,2):
        # The two integer products lie in [-6,6] and [-3.3e9,3.3e9].
        # Group all equal cases, without rounding or hashing coordinates.
        head = (h@g) @ k.T
        body = (t*w) @ u.T
        assert abs(head).max()<=6
        code = 13*body + head + 6
        if h is k:
            np.fill_diagonal(code,6)
        for item in np.unique(code).tolist():
            s,rem = divmod(item,13)
            signed_sum(rem-6,A*C/9,s,4*B*D)
    if len(w)>d-48:
        assert rank(np.vstack(spans))<=d-48
    return len(a),len(pure),sum(len(h) for h,_,_,_ in groups),reserved,len(lost)


def ownership(x, g, z, classes, reserved):
    matrices = integers(z['T'], 100)
    assert matrices.shape==(classes,48,48)
    assert np.all((matrices @ g) @ matrices.transpose(0,2,1) == g)
    # First occurrence wins. Put all reserved heads before all ordinary copies.
    # Each coordinate partial sum is at most 48*100*100 < 2^24.
    pool = np.empty((len(reserved)+classes*len(x),48),dtype='i1')
    pool[:len(reserved)] = reserved
    images = pool[len(reserved):].reshape(classes,len(x),48)
    xf = x.astype('f4')
    for i, t in enumerate(matrices):
        v = xf @ t.astype('f4')
        assert abs(v).max()<=127
        images[i] = v
    unique, first = np.unique(keys(pool),return_index=True)
    keep = np.zeros(len(pool),dtype=bool)
    keep[first] = True
    keep = keep[len(reserved):].reshape(classes,len(x))
    del first
    local = integers(z['extra_local'],100)
    label = integers(z['extra_class'],classes)
    assert label.shape==(len(local),) and (label>=0).all() and (label<classes).all()
    check_heads(local,g)
    extra = np.empty_like(local)
    for i in np.unique(label):
        ids = np.where(label==i)[0]
        u = local[ids]
        extra[ids] = u @ matrices[i]
        # Distinct signed local donors in a class and their surviving incumbents.
        y = u @ g
        within = y @ u.T
        np.fill_diagonal(within,0)
        assert within.max()<=2 and 48*int(abs(y).max())*int(abs(x).max())<2**24
        assert (y.astype('f4') @ xf[keep[i]].T).max()<=2
    k = keys(extra)
    assert len(np.unique(k))==len(k)
    j = np.searchsorted(unique,k)
    assert not (unique[j[j<len(unique)]] == k[j<len(unique)]).any()
    return int(keep.sum()),len(local)


def replay():
    raw = (HERE/'comparison.json').read_bytes()
    assert sha256(raw).hexdigest()==BASELINE
    old = {r['dimension']:r['lower_bound'] for r in json.loads(raw)['bounds']}
    result = []
    with np.load(HERE/'certificate.npz',allow_pickle=False) as data:
        g = integers(data['gram'], 100)
        assert g.shape==(48,48) and sha256(g.astype('<i8').tobytes()).hexdigest()==GRAM
        x = integers(data['local'],100)
        check_local(x,g)
        print(f'Class of {len(x):,} signed vectors. Checked {len(x)*(len(x)-1)//2:,} pairs.',flush=True)
        for d in range(49,60):
            prefix = f'{d}_'
            z = {k[len(prefix):]:data[k] for k in data.files if k.startswith(prefix)}
            classes,pure,special,reserved,retired = tail(d,z,g)
            kept,extra = ownership(x,g,z,classes,reserved)
            total = SHELL + kept + extra + pure + special - retired
            gain = total-old[d]
            assert gain>0
            row = dict(dimension=d,comparison=old[d],local=len(x),classes=classes,
                       retained=kept,refill=extra,pure=pure,exceptional=special,
                       retired=retired,lower_bound=total,gain=gain)
            result.append(row)
            print(f'{d}D  {old[d]:,} -> {total:,}  (+{gain:,})',flush=True)
    return result


if __name__ == '__main__':
    result = replay()
    assert result==json.loads((HERE/'claims.json').read_text())
    print('PASS. Inherited: P48p Gram identification, minimum 6 and shell size 52,416,000.')
