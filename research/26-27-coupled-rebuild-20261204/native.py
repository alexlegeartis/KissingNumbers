"""Build whole native-fibre candidate menus against exact exterior projections."""

import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT/'research/26-27-section-rebuild-20261204'))
from sections import authenticate, BASE26, BASE27, OCTAD, shell


def load(dim, certificate):
    s = shell().astype(np.int16)
    if dim == 26:
        with np.load(authenticate(certificate, BASE26), allow_pickle=False) as z:
            x = np.r_[np.pad(np.delete(s, z['deleted_leech_indices'], axis=0), ((0, 0), (0, 2))),
                      z['added_integer']]
            frac, den = z['fraction_numerators'], z['fraction_denominators']
    else:
        archive = ROOT/'research/dim27_discrete_20261121/data/d27_coordinates.npz'
        with np.load(authenticate(archive, BASE27), allow_pickle=False) as z:
            x = z['points'].astype(np.int16)
        frac, den = np.zeros((0, dim), np.int64), np.zeros(0, np.int64)
    return s, x, frac, den


def classify(s, x):
    d = x.shape[1]
    j = np.setdiff1d(np.arange(24), OCTAD)
    k = np.r_[OCTAD, np.arange(24, d)]
    fibres = defaultdict(list)
    for r in s[np.sum(s[:, j]**2, axis=1) == 64]:
        fibres[tuple(r[j])].append(tuple(r[list(OCTAD)]))
    groups = defaultdict(list)
    for w, body in fibres.items():
        groups[tuple(sorted(body))].append(w)
    frames = np.asarray(list(groups), dtype=np.int16)
    w = np.asarray(list(groups.values()), dtype=np.int16)
    assert w.shape == (135, 32, 16) and frames.shape == (135, 16, 8)
    body, tail, comp = ((x[:, i]**2).sum(1) for i in (list(OCTAD), np.arange(24, d), j))
    native = (comp == 64) & (((tail == 0) & (body == 64)) | ((tail == 32) & (body == 32)))
    location = np.full(len(x), -1, dtype=np.int16)
    lut = {tuple(p): h for h, row in enumerate(w) for p in row}
    current = defaultdict(set)
    for ix in np.flatnonzero(native):
        ww = tuple(x[ix, j])
        current[ww].add(tuple(x[ix, k])); location[ix] = lut[ww]
    exceptional = {c for c, group in enumerate(w)
                   if len({frozenset(current[tuple(row)]) for row in group}) != 1}
    active = np.array([c for c in range(len(w)) if c not in exceptional])
    assert len(active) >= 128
    return j, k, w, frames, location, exceptional, active, current


def projected_exterior(w, fixed, j, k):
    # Products of integer coordinates and all their partial sums are exact in
    # binary32 at these scales. The resulting integer maxima are stored.
    resid, tag = np.unique(fixed[:, k], return_inverse=True, axis=0)
    f = fixed[:, j].astype(np.float32).T
    maxima = np.full((len(w), len(resid)), -129, dtype=np.int16)
    for c, v in enumerate(w):
        value = (v.astype(np.float32) @ f).max(0).astype(np.int16)
        np.maximum.at(maxima[c], tag, value)
    return resid, maxima


def signed_choices(axes, n_tail):
    i, j = np.where(np.triu(axes @ axes.T == 0, 1))
    parents = axes[i] + axes[j]
    assert (parents % 2 == 0).all()
    tail = np.array([q for q in product((-4, 0, 4), repeat=n_tail)
                     if np.count_nonzero(q) == 2], dtype=np.int16)
    body = parents // 2
    root = np.pad(axes, ((0, 0), (0, n_tail)))
    mids = np.c_[np.repeat(body, len(tail), axis=0), np.tile(tail, (len(body), 1))]
    return np.r_[root, mids]


def create(a):
    s, x, frac, den = load(a.dim, a.certificate)
    j, k, w, frames, loc, special, active, current = classify(s, x)
    outside = x[~np.isin(loc, active)]
    omit = np.zeros(len(outside), dtype=bool)
    if a.rebuild_heads:
        omit |= ((outside[:, :24]**2).sum(1) == 64) & ((outside[:, 24:]**2).sum(1) == 64)
    if a.rebuild_kernel:
        omit |= not_in_exterior(outside, j)
    fixed = outside[~omit]
    paid = outside[omit]
    print('frozen exterior', len(fixed), 'held for joint rebuild', len(paid),
          'exceptional classes', sorted(special), flush=True)
    resid, maxima = projected_exterior(w, fixed, j, k)
    f = w.reshape(-1, 16).astype(np.float32)
    cross = (f @ f.T).reshape(len(w), 32, len(w), 32).max(axis=(1, 3)).astype(np.int16)
    parts, cls, is_old = [], [], []
    for c in active:
        opts = signed_choices(frames[c], a.dim-24)
        ok = np.all(opts.astype(np.float32) @ resid.astype(np.float32).T <= 64-maxima[c], axis=1)
        if len(frac) and not a.rebuild_kernel:
            assert not np.any(frac[:, j])
            ok &= (opts.astype(np.int64) @ frac[:, k].T <= 64*den).all(1)
        opts = opts[ok]
        old = np.array([tuple(v) in current[tuple(w[c, 0])] for v in opts])
        assert old.sum() == len(current[tuple(w[c, 0])])
        parts.append(opts); cls.extend([c]*len(opts)); is_old.extend(old)
    rows = np.concatenate(parts)
    cls, old = np.asarray(cls, dtype=np.int16), np.asarray(is_old, dtype=bool)
    assert len(fixed)+len(paid)+32*old.sum() == len(x)
    print('candidate rows', len(rows), 'incumbent', int(old.sum()), 'weights ×32', flush=True)
    print('source class sizes', sorted(Counter(np.bincount(cls[old], minlength=len(w))).items()), flush=True)
    np.savez_compressed(a.output, rows=rows, cls=cls, old=old, cross=cross, w=w,
                        fixed=fixed, paid=paid, frac=frac, den=den, j=j, k=k,
                        outside=outside, baseline=len(x)+len(frac), active=active)


def not_in_exterior(x, j):
    return ~np.any(x[:, j] != 0, axis=1)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('dim', type=int, choices=(26, 27))
    p.add_argument('certificate', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--rebuild-heads', action='store_true')
    p.add_argument('--rebuild-kernel', action='store_true')
    create(p.parse_args())


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
