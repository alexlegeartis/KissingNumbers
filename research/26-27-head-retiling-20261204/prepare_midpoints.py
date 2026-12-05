"""Build invariant midpoint-core inputs directly from authenticated witnesses."""

import argparse
import itertools
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'26-27-coupled-rebuild-20261204'))
from native import load
sys.path.insert(0, str(HERE.parents[1]/'common'))
from golay import golay24

GEN = {
    26: (8385418, 8391797, 307594, 987906, 1728778, 3322370),
    27: (8385418, 8391797, 307594, 1405448, 3322370, 987906),
}


def row_set(x):
    return {tuple(b) for b in x}


def preparation(d, cert):
    _, pin, _, _ = load(d, cert)
    t2 = (pin[:, 24:]**2).sum(1)
    ids = np.flatnonzero(t2 == 32)
    x = pin[ids].astype(np.int16)
    assert len(x) == {26: 8832, 27: 26496}[d]
    for t in np.unique(x[:, 24:], axis=0):
        u = row_set(x[(x[:, 24:] == t).all(1), :24])
        assert len(u) == 2208 and u == row_set(x[(x[:, 24:] == -t).all(1), :24])
    h = [0]
    for b in GEN[d]:
        h += [b ^ c for c in h]
    code = golay24().astype(np.int64) @ (1 << np.arange(24))
    assert len(set(h)) == 64 and set(h) <= set(code)
    core = np.ones(len(x), dtype=bool)
    y = x.copy()
    stock = row_set(x)
    for b in h:
        sign = 1-2*((b >> np.arange(24)) & 1)
        y[:, :24] = x[:, :24]*sign
        core &= np.array([tuple(row) in stock for row in y])
    assert core.sum() == {26: 8192, 27: 24832}[d]
    assert all(row_set(x[core & (x[:, 24:] == t).all(1), :24]) ==
               row_set(x[core & (x[:, 24:] == -t).all(1), :24])
               for t in np.unique(x[:, 24:], axis=0))
    return pin, t2, code, h, ids, core


def tail_poly_inputs(d, pin, h, ids, core, code, path):
    x = pin[ids].astype(np.int16)
    rank = np.r_[np.flatnonzero(core), np.flatnonzero(~core)]
    for tag, labels in (('octad', [i for i in code if int(i).bit_count() == 8]),
                        ('tetra', [((1 << 24)-1) ^ sum(1 << i for i in p)
                                   for p in itertools.combinations(range(24), 4)]),
                        ('line', [((1 << 24)-1) ^ (1 << i) for i in range(24)])):
        with (path / f'poly{d}_{tag}.in').open('wb') as f:
            np.array([d, len(ids), core.sum(), len(h), len(labels), 0], np.int32).tofile(f)
            np.array(h, np.int32).tofile(f)
            np.array(labels, np.int32).tofile(f)
            ids[rank].astype(np.int32).tofile(f)
            np.pad(x[rank], ((0, 0), (0, 27-d))).tofile(f)


def norm6_input(d, pin, t2, h, ids, core, code, path):
    # The integer stock outside the old axial heads is enforced by the search.
    # Other signed axes can be checked optionally for individual donors.
    a = ids[core]
    m = np.flatnonzero((t2 > 0) & (t2 != 64))
    mid = np.setdiff1d(m, a)
    ae = np.flatnonzero(t2 == 64)
    v = np.r_[a, mid, ae]
    with (path / f'norm6_{d}.in').open('wb') as f:
        np.array([d, len(v), len(a), len(a)+len(mid), len(h), len(code)], np.int32).tofile(f)
        np.array(h, np.int32).tofile(f)
        code.astype(np.int32).tofile(f)
        v.astype(np.int32).tofile(f)
        np.pad(pin[v].astype(np.int16), ((0, 0), (0, 27-d))).tofile(f)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension', type=int, choices=(26, 27))
    p.add_argument('output', type=Path)
    p.add_argument('--certificate26', type=Path)
    a = p.parse_args()
    if a.dimension == 26 and not a.certificate26:
        p.error('26D requires its pinned --certificate26')
    a.output.mkdir(parents=True, exist_ok=True)
    pin, t2, code, h, ids, core = preparation(a.dimension, a.certificate26)
    tail_poly_inputs(a.dimension, pin, h, ids, core, code, a.output)
    norm6_input(a.dimension, pin, t2, h, ids, core, code, a.output)
    print(a.dimension, 'midpoints', len(ids), 'invariant stock', int(core.sum()))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
