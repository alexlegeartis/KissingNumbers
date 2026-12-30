"""Reproduce the 59-68D gains, including the additional 12-site layers."""
from fractions import Fraction as F
from itertools import combinations, product
import json
import gzip
import struct
import shutil
import tempfile
from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location

from expand import ROOT, write_banks
from sign_bounds import check_bounds

if not __debug__:
    raise SystemExit('Enable Python assertions')

PARENT = ROOT.parent / 'dim59-68-binary-projections'
spec = spec_from_file_location('projection', PARENT / 'verify.py')
v = module_from_spec(spec)
spec.loader.exec_module(v)


def masks(folder, name):
    """Read only supports from the already verified parity certificates."""
    raw = gzip.decompress((folder / (name + '.gz')).read_bytes())
    off = 0
    while off < len(raw):
        x, n = struct.unpack_from('<QH', raw, off)
        yield x
        off += 10 + 5*n
    assert off == len(raw)


def check12(folder):
    words = [int(x, 16) for x in (ROOT / 'orbits' / 'weight12.txt').read_text().splitlines()]
    assert len(set(words)) == len(words) == 480
    assert all(0 <= x <= v.FULL and x.bit_count() == 12 for x in words)
    assert len(v.basis(v.SPACE + words)) == 30
    assert max((x & y).bit_count() for x, y in combinations(words, 2)) == 4
    tests = 0
    for name in ['body65'] + [f'pairs{a}' for a in v.TAGS] + [
            f'split{a}{k}' for a in v.TAGS for k in range(2)]:
        other = list(masks(folder, name))
        cap = 8 if name == 'body65' else 6
        assert max((x & y).bit_count() for x in words for y in other) <= cap
        tests += len(words) * len(other)

    # Parity check columns (1,j) over F2, first 12 or all 16 labels.
    def code(n):
        return [x for x in range(1 << n) if x.bit_count() % 2 == 0 and
                all(sum((j >> k) & 1 for j in v.bits(x)) % 2 == 0 for k in range(4))]
    h12, h16 = code(12), code(16)
    assert len(h12) == 128 and len(h16) == 2048
    for H in (h12, h16):
        # Linear by definition, so this checks every difference.
        assert min(x.bit_count() for x in H if x) == 4
    shifts = (0, 3, 5)
    for a, b in combinations(shifts, 2):
        assert min((x ^ a ^ b).bit_count() for x in h12) >= 2
    v.gate(16 - 2*4, 16, 16)   # 68D, or fixed axis and sign in 67D
    v.gate(12 - 4, 16, 16)     # opposite axial signs
    v.gate(12 - 2*2, 16, 16)   # different axes
    v.gate(4 + 4, 16, 16)      # different body supports
    v.gate(8, 16, 16)          # ordinary sparse
    v.gate(4, 16, 4)           # affine four-sets
    v.gate(12, 16, 64)         # unweighted dense
    v.gate(2, 16, 1)           # all pure tail directions, by Cauchy
    profiles = [(-558229, 105952, 154047, 40547),
                (160809, -557420, 100000, 40547),
                (103127, 157232, -557870, -40547)]
    for k in (3, 4):
        tails = [tuple(s*2*(j == i) for j in range(3)) for i in range(3)
                 for s in (-1, 1)] if k == 3 else list(product((-1, 1), repeat=4))
        roots = [r for r in product((-1, 0, 1), repeat=k) if v.dot(r, r) == 2]
        for y in tails:
            assert v.dot(y, y) == 4
            for z in roots:
                assert v.dot(y, z) <= 2
                v.gate(6 + v.dot(y, z), 16, 16)
                a = F(31, 10)
                v.gate(12 + a*v.dot(y, z), 16, 64 + 2*a*a)
            for raw in profiles:
                *p, t = [F(b, 100000) for b in raw]
                assert min(map(abs, p)) >= 1
                inc = sum(abs(b)-1 for b in p)
                v.gate(12 + inc + t*(y[0]+y[1]), 16, 61 + v.dot(p,p) + 2*t*t)
    print('Additional 12-site tests', tests, 'mixed and', len(words)*(len(words)-1)//2, 'internal')
    return {67: len(words)*len(h12)*6, 68: len(words)*len(h16)}



def run():
    old = json.loads((PARENT / 'claims.json').read_text())
    assert [r['dimension'] for r in old] == list(range(59, 69))
    # Reuse the published projection verifier with its own code and DG inputs.
    # Only the support banks and comparison counts differ from the parent.
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for d in range(59, 66):
            shutil.copyfile(ROOT / f'body{min(64,d)}.gz', folder / f'body{d}.gz')
        shutil.copyfile(PARENT / 'check.cpp', folder / 'check.cpp')
        write_banks(folder)
        v.HERE = folder
        v.PREV = [r['lower_bound'] for r in old]
        rows = v.verify()
        extra = check12(folder)
    for r in rows:
        d = r['dimension']
        r['weight12'] = extra.get(d, 0)
        r['lower_bound'] += r['weight12']
        r['gain'] += r['weight12']
        assert r['gain'] == r['lower_bound'] - r['comparison'] > 0
        print(d, r['lower_bound'], 'gain', r['gain'])
    assert rows == json.loads((ROOT / 'claims.json').read_text())
    check_bounds(v, ROOT, rows)
    print('PASS 59-68D support exchanges, attached layers and fixed-check bounds')


if __name__ == '__main__':
    run()
