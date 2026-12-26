"""Exact replay of the signed support extensions. Requires Python 3.10+."""
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
BASE = {34: 404280, 35: 456460, 37: 599636, 38: 685644}
proof = run_path(str(HERE.parent / 'dim35-37-octad-rebuild' / 'verify.py'))
require = proof['require']
axes = proof['axes']


def expand(family, d):
    """Enumerate the two-check affine code of negative masks on an octad."""
    h, p, a, q, b = family
    require(all(type(x) is int for x in family) and 0 <= h < 1 << d
            and h.bit_count() == 8, 'half support')
    require(p > 0 and q > 0 and p != q and (p | q) == h and a in (0, 1) and b in (0, 1),
            'independent covering checks')
    signs = []
    word = h
    while True:
        if (p & word).bit_count() % 2 == a and (q & word).bit_count() % 2 == b:
            signs.append([h, word])
        if not word:
            break
        word = (word - 1) & h
    require(len(signs) == 64, 'half family size')
    return signs


def verify(d, data):
    dense, profiles = proof['dense_layers'](d, data['dense'])
    partial = [row for family in data['half'] for row in expand(family, d)]
    sparse = dict(full=data['full'], partial=partial, stars=data['stars'])
    edges = proof['sparse_layers'](d, sparse, profiles)
    n, m, k = len(data['full']), len(partial), len(data['stars'])
    size = dense + 128*n + m + 16*k + 4*edges
    return dict(dimension=d, dense=dense, full_supports=n, partial_points=m,
                star_banks=k, root_edges=edges, comparison=BASE[d],
                lower_bound=size, gain=size - BASE[d])


def main():
    claims = json.loads((HERE / 'claims.json').read_text())
    require([r['dimension'] for r in claims] == list(BASE), 'dimensions')
    for claim in claims:
        d = claim['dimension']
        result = verify(d, json.loads((HERE / f'd{d}.json').read_text()))
        require(result == claim and result['gain'] > 0, 'population ledger')
        print(f"PASS {d}D  {result['lower_bound']:,}  (+{result['gain']:,})")


if __name__ == '__main__':
    main()
