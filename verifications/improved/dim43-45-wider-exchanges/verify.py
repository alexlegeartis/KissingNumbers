"""Verify local exchanges in 43D and 45D and a common rotation in 44D."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from math import isqrt
import subprocess
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / 'dim41-45-coupled-exchanges'
spec = spec_from_file_location('coupled', PREVIOUS / 'verify.py')
coupled = module_from_spec(spec)
spec.loader.exec_module(coupled)
old = coupled.old

PINS = {
    **coupled.PINS,
    PREVIOUS / 'gain43.npz': '7bcdb10339e013c974a278121b1d6ff01f3d32f2cf4b4d8ecd1ead3fa2c9f9d4',
}
BASE = {43: 2921660, 44: 4940969, 45: 7656143}
DEN = 10**14


def section43(patch, args, pool):
    data = np.load(old.AFF / 'configuration_43.npz')
    g, c, r, w = (data[key].astype(np.int64)
                  for key in ('gram', 'residues', 'radii', 'populations'))
    scale = int(data['denominator'])
    metric = np.zeros((43, 43), np.int64)
    metric[:40, :40], metric[40:, 40:] = g, 3*np.eye(3, dtype=np.int64)
    parent = np.load(coupled.OLD / 'parent43.npz')
    heads = parent['heads'].astype(object)
    body = np.vstack((data['tiny_bodies'], parent['additional_bodies'])).astype(object)
    tiny = old.bounded(patch['tiny'], len(body)-1)
    assert tiny.ndim == 1 and tiny.min() >= 0 and len(np.unique(tiny)) == len(tiny)
    points = np.column_stack((int(data['tiny_denominator'])*body, parent['tiny_heads']))
    pure = np.delete(parent['pure'], 4, axis=0).astype(object)
    fixed = np.vstack((np.delete(points, tiny, axis=0),
                       np.column_stack((np.zeros((len(pure), 40), object), pure)),
                       np.load(coupled.OLD / 'change43.npz')['rays'],
                       np.load(PREVIOUS / 'gain43.npz')['rays']))
    assert int(w.sum()) + len(fixed) + len(tiny) == BASE[43]
    rays = old.bounded(patch['rays'], 10**13)
    groups = old.bounded(patch['groups'], len(c)-1)
    removed = old.bounded(patch['remove'], 32767)
    assert groups.shape == (len(removed),) and groups.min() >= 0
    norms = old.pairwise(rays, metric)
    coupled.against_individuals(rays, metric, norms, fixed)
    forms = rays[:, :40].astype(object) @ g
    jobs = {j: (c[j], int(r[j]), int(w[j])) for j in range(len(c))}
    for j, x in old.shells(43, g, 3, 3, jobs, args):
        x = coupled.retain(x, removed[groups == j])
        if not len(x):
            continue
        p = coupled.maxima(forms, x, pool)
        h = heads[j]
        q = 3*(scale**2*int(r[j]) + h @ h)
        offset = 3*rays[:, 40:].astype(object) @ h
        for i, v in enumerate(p):
            assert old.le(2*(scale*int(v)+offset[i]), q*norms[i]), (43, j, i)
    return BASE[43] - len(removed) - len(tiny)


def rotation(skew, metric):
    m = metric.astype(object)
    assert skew.shape == m.shape and np.array_equal(skew, -skew.T)
    a = m @ skew.astype(object)
    assert not (a @ m + m @ a.T).any()
    form = a @ m @ a.T
    coupled.eliminate(DEN**2*m - 625*form)
    eye = 2*DEN*np.eye(len(a), dtype=object)
    b = coupled.eliminate((eye-a).T, (eye+a).T)
    lhs = b @ (eye-a)
    d = int(lhs[0, 0]) // int((eye+a)[0, 0])
    assert d > 0 and np.array_equal(lhs, d*(eye+a))
    return b, d, form


def exceptional(x, form, r):
    # Rows with ||x A|| / ||x|| <= 3/200 are safe in both directions.
    # Round each coefficient down, then allow for either sign of x_i x_j.
    length = int(abs(x).sum(1).max())
    div = int(abs(form).max())*length**2 // 2**62 + 1
    p = form // div
    assert int(abs(p).max())*length**2 < 2**63
    p = p.astype(np.int64)
    cutoff = (9*DEN**2*8748*r // 40000 - (div-1)*length**2) // div
    parts = []
    for i in range(0, len(x), 32768):
        v = x[i:i+32768].astype(np.int64)
        parts.append(v[((v @ p)*v).sum(1) > cutoff])
    return np.vstack(parts)


def integer_filter(x, y, b, d, metric, r):
    """Integer vectors and a cutoff that retains every possible violation."""
    scale, step = 10**9, 400000000
    # Cholesky only proposes an integer factor. Its error, including the
    # rounding of the rotated factor, is bounded by an exact matrix residual.
    right = np.rint(scale*np.linalg.cholesky(metric)).astype(object)
    right = np.array([[int(v) for v in row] for row in right], dtype=object)
    left = (b @ right + d//2) // d
    residual = d*(left @ right.T) - scale**2*(b @ metric.astype(object))
    error = int(abs(residual).max())

    def compress(rows, factor):
        u = int(abs(rows).sum(1).max())
        assert u*int(abs(factor).max()) + step < 2**63
        chunks = []
        for lo in range(0, len(rows), 32768):
            a = (rows[lo:lo+32768] @ factor.astype(np.int64) + step//2) // step
            assert int(abs(a).max()) <= 2000
            chunks.append(a.astype(np.int16))
        a = np.vstack(chunks)
        return a, u, int(abs(a).sum(1).max())

    a, u, s = compress(x, left)
    c, v, t = compress(y, right)
    limit = isqrt(scale**4 * 8748**2 * r * 72) // 2
    rounding = step**2 * (2*(s+t) + 44) // 4
    cutoff = (limit - (u*v*error + d-1)//d - rounding) // step**2
    assert 0 < cutoff < 2**31
    return a, c, cutoff


def filtered_pairs(a, c, cutoff, executable):
    with tempfile.TemporaryDirectory() as tmp:
        source = Path(tmp)/'vectors'
        target = Path(tmp)/'pairs'
        with source.open('wb') as stream:
            np.array([len(a), len(c), cutoff], dtype=np.int32).tofile(stream)
            a.tofile(stream)
            c.tofile(stream)
        subprocess.run([executable, source, target], check=True)
        result = np.fromfile(target, np.int32)
    assert len(result) == 1 + 2*int(result[0])
    pairs = result[1:].reshape(-1, 2)
    assert (pairs >= 0).all() and (pairs < [len(a), len(c)]).all()
    return pairs


def check_filter(executable):
    # Exercise multiple groups of tiles, row padding, signed arithmetic,
    # strict threshold comparisons and the final short column tile.
    rng = np.random.default_rng(44)
    a = rng.integers(-2000, 2001, (271, 44), dtype=np.int16)
    c = rng.integers(-2000, 2001, (517, 44), dtype=np.int16)
    dots = a.astype(np.int64) @ c.T
    cutoff = int(dots[dots > 0][0])
    got = filtered_pairs(a, c, cutoff, executable)
    assert sorted(map(tuple, got.tolist())) == list(zip(*np.where(dots > cutoff)))


def compare(x, y, b, d, metric, r, pool, executable):
    if not len(x) or not len(y):
        return
    # Use two integer divisions to enclose x R M. All roundoff in the
    # enclosure is charged with the least favorable signs.
    scale, div = 10**7, 10**4
    p = (b @ metric)*(scale*div) // d
    u = int(abs(x).sum(1).max())
    v = int(abs(y).sum(1).max())
    assert int(abs(p).max())*u < 2**63
    forms = (x @ p.astype(np.int64)) // div
    assert int(abs(forms).max())*v < 2**53
    if executable:
        small_x, small_y, cutoff = integer_filter(x, y, b, d, metric, r)
        pairs = filtered_pairs(small_x, small_y, cutoff, executable)
        print(f'Integer filter leaves {len(pairs):,} pairs', flush=True)
        peak = 0
        for lo in range(0, len(pairs), 32768):
            i, j = pairs[lo:lo+32768].T
            peak = max(peak, int((forms[i]*y[j]).sum(1).max()))
    else:
        # Products and partial sums are exact integers in binary64.
        a = forms.astype(np.float64)
        c = y.astype(np.float64)

        def block(i):
            return max((a[i:i+256] @ c[j:j+8192].T).max() for j in range(0, len(y), 8192))
        peak = int(max(pool.map(block, range(0, len(x), 256))))
    upper = div*peak + (u+div-1)*v
    assert old.le(2*upper, (8748*scale*div)**2*r*72), (r, peak)


def section44(patch, args, pool):
    metric, jobs = coupled.geometry44()
    rays = old.bounded(patch['rays'], 10**14)
    old.pairwise(rays, metric)
    b, d, form = rotation(old.bounded(patch['skew'], 10**15), metric)
    rotated = rays @ b
    outer = {}
    for j, x in old.shells(44, metric, 324, 8748, jobs, args):
        r = jobs[j][1]
        for ray in (rotated if j == 7 else rays):
            old.long_test(ray, metric, x, 8748*r)
        if j == 7:
            core = exceptional(x, form, r)
        else:
            outer.setdefault(r, []).append(exceptional(x, form, r))
    for r, parts in outer.items():
        x = np.vstack(parts)
        print(f'Checking {len(x):,} × {len(core):,} residual pairs at radius {r}', flush=True)
        compare(x, core, b, d, metric, r, pool, args.filter44)
    return sum(w for _, _, w in jobs.values())


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dimensions', nargs='*', type=int)
    parser.add_argument('--cache', help='Directory for reusable enumeration files')
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--cxx', default='g++')
    parser.add_argument('--filter44', help='path to the optional compiled integer CUDA filter')
    args = parser.parse_args()
    if args.filter44:
        check_filter(args.filter44)
    assert args.workers > 0
    for path, digest in PINS.items():
        assert sha256(path.read_bytes()).hexdigest() == digest, path
    claims = json.loads((HERE / 'claims.json').read_text())
    assert [r['dimension'] for r in claims] == list(BASE)
    for dim in args.dimensions or BASE:
        print(f'Checking {dim}D', flush=True)
        with np.load(HERE / f'gain{dim}.npz', allow_pickle=False) as data:
            patch = dict(data)
        assert patch['rays'].shape[1] == dim
        with ThreadPoolExecutor(args.workers) as pool:
            if dim == 43:
                retained = section43(patch, args, pool)
            elif dim == 44:
                retained = section44(patch, args, pool)
            elif dim == 45:
                retained = coupled.section45(patch, args, pool)
            else:
                parser.error('Choose 43, 44 or 45')
        added = len(patch['rays'])
        total = retained + added
        gain = total - BASE[dim]
        assert gain > 0 and dict(dimension=dim, retained=retained, added=added,
                                 lower_bound=total, comparison=BASE[dim], gain=gain) in claims
        print(f'PASS {dim}D {total:,} (+{gain})', flush=True)


if __name__ == '__main__':
    main()
