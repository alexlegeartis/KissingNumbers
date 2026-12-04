"""Exact full-shell symmetry images and two-copy recombinations.

All coordinates are primitive tuples (numerator, positive denominator), at
norm squared 128. Classic Leech-shell pairs need no repeated dot products.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'common'))
from golay import golay24
from m24 import find_autos


def keys(x):
    return np.ascontiguousarray(x, dtype='<i2').view(f'V{2*x.shape[1]}').ravel()


def primitive(x):
    g = np.gcd.reduce(x, axis=1)
    y = x // g[:, None]
    assert np.abs(y).max(initial=0) < 32768 and y[:, -1].min(initial=1) > 0
    return y.astype(np.int16)


def sextets(code):
    index = {}
    for word in code[code.sum(1) == 8]:
        octad = set(np.flatnonzero(word))
        for tetrad in combinations(sorted(octad), 4):
            index.setdefault(tetrad, []).append(tuple(sorted(octad.difference(tetrad))))
    frames = sorted({tuple(sorted([k] + v)) for k, v in index.items()})
    assert len(frames) == 1771
    assert all(sorted(sum(x, ())) == list(range(24)) for x in frames)
    return frames


def hadamard(frame):
    h = np.zeros((24, 24), dtype=np.int16)
    for indices in frame:
        h[np.ix_(indices, indices)] = 1 - 2*np.eye(4, dtype='i2')
    h[list(frame[0])] *= -1
    assert np.array_equal(h.astype('i8') @ h.T, 4*np.eye(24, dtype='i8'))
    return h


def normcheck(x):
    return np.all(np.sum(x[:, :-1].astype('i8')**2, axis=1) == 128*x[:, -1].astype('i8')**2)


def coordinates(x, frac, den):
    return primitive(np.r_[np.c_[x, np.ones(len(x), dtype='i2')], np.c_[frac, den]])


def iscore(x, shell):
    return (x[:, -1] == 1) & np.all(x[:, 24:-1] == 0, axis=1) & np.isin(keys(x[:, :24]), shell)


def graph(x, y, xc, yc):
    if len(x) == 0 or len(y) == 0:
        return csr_matrix((len(y), len(x)), dtype='i1')
    # Cauchy bounds the sum of absolute coordinate products, including
    # every partial sum, so binary32 or binary64 is integer-exact.
    mag = 128*int(x[:, -1].max(initial=1))*int(y[:, -1].max(initial=1))
    assert mag < 2**53
    tp = np.float32 if mag < 2**24 else np.float64
    ii, jj = [], []
    for bi, ai in [(np.flatnonzero(yc), np.flatnonzero(~xc)),
                   (np.flatnonzero(~yc), np.arange(len(x)))]:
        if not len(bi) or not len(ai):
            continue
        a, b = x[ai].astype(tp), y[bi].astype(tp)
        A = np.ascontiguousarray(a[:, :-1].T)
        for t in range(0, len(b), 128):
            v = b[t:t+128]
            i, j = np.nonzero(v[:, :-1].copy() @ A > 64*v[:, -1, None]*a[:, -1])
            ii.append(bi[t+i]); jj.append(ai[j])
    r = np.concatenate(ii) if ii else np.empty(0, dtype='i4')
    c = np.concatenate(jj) if jj else np.empty(0, dtype='i4')
    return csr_matrix((np.ones(len(r), dtype='i1'), (r, c)), shape=(len(y), len(x)))


def solution(g, match, neutral=0, rng=None):
    """Return incoming indices in an optimal independent set of this bipartite graph."""
    chosen = np.zeros(g.shape[0], dtype=bool)
    rev = np.full(g.shape[1], -1, dtype='i4')
    active = match != -1
    rev[match[active]] = np.flatnonzero(active)
    j = rev[g.indices]
    def closure(seeds, cap=None):
        new = set(int(i) for i in seeds)
        todo = list(new)
        while todo:
            i = todo.pop()
            for k in j[g.indptr[i]:g.indptr[i+1]]:
                if k < 0:
                    return None
                if k not in new and not chosen[k]:
                    new.add(k)
                    if cap is not None and len(new) > cap:
                        return None
                    todo.append(k)
        return new
    required = closure(np.flatnonzero(~active))
    assert required is not None
    chosen[list(required)] = True
    if neutral:
        remaining = neutral
        starts = np.flatnonzero((np.diff(g.indptr) <= 8) & ~chosen)
        for i in rng.permutation(starts)[:250]:
            if chosen[i]:
                continue
            c = closure([i], remaining)
            if c:
                chosen[list(c)] = True
                remaining -= len(c)
                if remaining <= 0:
                    break
    a = np.unique(g[chosen].indices)
    assert np.count_nonzero(chosen) - len(a) == np.count_nonzero(~active)
    return np.flatnonzero(chosen), a


def transform(x, matrix, div, tail_perm, tail_sign):
    y = x.astype('i8').copy()
    y[:, :24] = x[:, :24].astype('i8') @ matrix.T
    y[:, 24:-1] = div*x[:, 24+tail_perm].astype('i8')*tail_sign
    y[:, -1] *= div
    y = primitive(y)
    assert normcheck(y)
    return y


def one(item):
    i, source, matrix, div, tp, ts, label = item
    y = transform(SRC[source], matrix, div, tp, ts)
    flags = SRC_CORE[source]
    _, ca, cb = np.intersect1d(AKEY, keys(y), assume_unique=True, return_indices=True)
    ka = np.ones(len(A), dtype=bool); ka[ca] = False
    kb = np.ones(len(y), dtype=bool); kb[cb] = False
    ia, ib = np.flatnonzero(ka), np.flatnonzero(kb)
    g = graph(A[ia], y[ib], ACORE[ia], flags[ib])
    mt = maximum_bipartite_matching(g, perm_type='column')
    new, rm = solution(g, mt, neutral=NEUTRAL, rng=np.random.default_rng(i+1701))
    gain = len(new)-len(rm)
    dist = np.bincount(np.diff(g.indptr))
    q = np.arange(len(ib)) if DEGREE < 0 else np.flatnonzero(np.diff(g.indptr) <= DEGREE)
    gg = g[q]
    np.savez_compressed(OUT / f'{DIM}_{i:04d}.npz', incoming=y[ib[q]], degree=np.diff(gg.indptr),
                        blockers=ia[gg.indices], core=flags[ib[q]], matrix=matrix, divisor=div,
                        tail_perm=tp, tail_sign=ts, source=source)
    if len(new):
        keep = np.ones(len(A), dtype=bool); keep[ia[rm]] = False
        z = np.r_[A[keep], y[ib[new]]]
        np.savez_compressed(OUT / f'mix{DIM}_{i:04d}_{len(z)}.npz', points=z)
    return dict(test=i, type=label, source=source, exclusive=[len(ia), len(ib)],
                edges=int(g.nnz), gain=gain, swap=len(rm), degrees=dist.tolist())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension', type=int, choices=[26,27])
    p.add_argument('input', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--seed', type=int, default=224019)
    p.add_argument('--frames', type=int, default=48)
    p.add_argument('--workers', type=int, default=6)
    p.add_argument('--degree', type=int, default=8)
    p.add_argument('--neutral', type=int, default=256)
    p.add_argument('--local-every', type=int, default=0)
    p.add_argument('--anchor', type=Path)
    p.add_argument('--extra', type=Path, action='append', default=[])
    args = p.parse_args()
    global A, AKEY, ACORE, SRC, SRC_CORE, OUT, DIM, NEUTRAL, DEGREE
    DIM = d = args.dimension; OUT = args.output
    OUT.mkdir(exist_ok=True, parents=True)
    NEUTRAL, DEGREE = args.neutral, args.degree
    b = np.load(args.input)
    SRC = [coordinates(b[n], b['frac'], b['den']) for n in ('integer', 'retiled')]
    for more in args.extra:
        SRC.append(np.load(more)['points'].astype('i2'))
    A = np.load(args.anchor)['points'].astype('i2') if args.anchor else SRC[0]
    assert all(len(u) == len(np.unique(keys(u))) and normcheck(u) for u in [A]+SRC)
    AKEY = keys(A)
    sh = np.sort(keys(b['shell']))
    ACORE = iscore(A, sh)
    SRC_CORE = [iscore(x, sh) for x in SRC]
    np.savez_compressed(OUT / f'anchor{d}.npz', points=A, core=ACORE)
    rng = np.random.default_rng(args.seed)
    code = golay24()
    fs = sextets(code)
    autos = find_autos(code, max(4,args.frames//4), args.seed)
    ids = rng.choice(len(fs), args.frames, replace=False)
    ident = np.eye(24, dtype='i8')
    v = []
    neg = np.array([-1, 1], dtype='i2')
    for i, j in enumerate(ids):
        mat = hadamard(fs[j]).astype('i8')
        div = 2
        if i%4 == 1:
            mat = hadamard(fs[ids[i-1]]).astype('i8') @ mat; div = 4
        if i%4 >= 2:
            mat = ident[autos[(i//4) % len(autos)]] @ (mat if i%4==2 else ident)
            div = 2 if i%4==2 else 1
        if args.local_every and i%args.local_every==0:
            mat=ident.copy()
            div=1
        if i%3==2 and not (args.local_every and i%args.local_every==0):
            mat *= (1 - 2*code[rng.integers(len(code))].astype('i8'))[:,None]
        assert np.array_equal(mat @ mat.T, div**2*ident)
        image = b['shell'].astype('i8') @ mat.T
        assert np.all(image % div == 0)
        assert np.array_equal(np.sort(keys(image//div)), sh), ('does not fix Leech shell',i)
        v.append((i, (i//2)%len(SRC), mat, div, rng.permutation(d-24),
                  rng.choice(neg,d-24), ['sextet','product','sextet_M24','M24'][i%4]))
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context('fork')) as pool:
        for record in pool.map(one, v):
            print(json.dumps(record), flush=True)


if __name__ == '__main__':
    main()
