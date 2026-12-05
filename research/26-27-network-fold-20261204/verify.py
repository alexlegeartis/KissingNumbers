"""Verify a compressed Leech-shell packing in the (optional) field Q(sqrt(k))."""

import argparse
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'common'))
from leech import build


def shell():
    s = 2 * build().astype(np.int16)
    s = s[np.lexsort(s.T[::-1])]
    assert s.shape == (196560, 24) and np.all((s * s).sum(1) == 128)
    return s


def positive(a, b, k):
    """Test a + b sqrt(k) > 0 exactly over signed integers."""
    return ((b == 0) & (a > 0) |
            (b > 0) & ((a >= 0) | (k * b * b > a * a)) |
            (b < 0) & (a > 0) & (a * a > k * b * b))


def verify(path):
    with np.load(path, allow_pickle=False) as data:
        a, b = [data[key].astype(np.int64) for key in ('a', 'b')]
        rad = int(data['radicand'])
        omit = data['omit'].astype(np.int64)
        owners = data['owners'].astype(np.int64)
        n = int(data['count'])
        den = data['den'].astype(np.int64) if 'den' in data else np.ones(len(a), dtype=np.int64)
    assert rad in (2, 3) and a.shape == b.shape
    assert a.ndim == 2 and a.shape[1] in (26, 27)
    # Validating this bound also justifies exact binary32 GEMM for the
    # integer dot products. The inequalities themselves use signed integers.
    assert np.all((den > 0) & (den <= 256))
    assert np.all((a >= -4096) & (a <= 4096)) and np.all((b >= -4096) & (b <= 4096))
    assert np.all((a*a + rad*b*b).sum(1) == 128*den*den)
    assert np.all((a*b).sum(1) == 0)
    s = shell().astype(np.int64)
    assert np.array_equal(omit, np.unique(omit)) and np.all((0 <= omit) & (omit < len(s)))
    assert len(owners) <= len(a) and owners.shape[1:] == (2,)
    assert np.all(np.isin(owners, omit)) and np.all(owners[:, 0] != owners[:, 1])
    end = s[owners]
    m = len(owners)
    assert np.all(den[:m] == 1) and np.all(end.sum(1) == 2*a[:m, :24]) and not np.any(b[:m, :24])
    assert np.all((end[:, 0]*end[:, 1]).sum(1) == 64)
    # Any surviving root is distinct from both endpoints, so its dot product
    # with their average is <= 64. The remaining rows require a direct check.
    keep = np.ones(len(s), dtype=bool)
    keep[omit] = False
    shell_t = s[keep].astype(np.float32).T
    for start in range(m, len(a), 128):
        u = a[start:start+128, :24].astype('f')
        v = b[start:start+128, :24].astype('f')
        ar = (u @ shell_t).astype('i8') - 64*den[start:start+len(u), None]
        br = (v @ shell_t).astype('i8')
        assert not positive(ar, br, rad).any(), 'auxiliary-shell conflict'
    p, q = a.astype('f'), b.astype('f')
    rational = not np.any(b)
    # Visit each off-equator pair once. Squared norm 128 and dot <= 64
    # also rule out duplicate vectors, including across shells.
    for i in range(0, len(a), 256):
        j = min(i+256, len(a))
        ar = p[i:j] @ p[i:].T
        bound = 64*den[i:j, None]*den[i:]
        if rational:
            bad = ar > bound
        else:
            ar = (ar + rad*(q[i:j] @ q[i:].T)).astype('i8') - bound
            br = (p[i:j] @ q[i:].T + q[i:j] @ p[i:].T).astype('i8')
            bad = positive(ar, br, rad)
        bad[:, :j-i] &= np.triu(np.ones((j-i, j-i), dtype=bool), 1)
        assert not bad.any(), 'off-equator conflict'
    assert int(keep.sum()) + len(a) == n
    print(f'{a.shape[1]}D verified {n} points ({keep.sum()} Leech, {m} midpoint, {len(a)-m} auxiliary)')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('witness', nargs='+', type=Path)
    for path in parser.parse_args().witness:
        verify(path)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
