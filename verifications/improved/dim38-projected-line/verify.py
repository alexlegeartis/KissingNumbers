"""Reconstruct the projected 38D line, square banks, signed octads and roots."""
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / 'dim38-five-sign-cosets'
prior = run_path(str(HERE.parent / 'dim38-40-projective-sign-layers' / 'verify.py'))
original = prior['original']
require, span = original['require'], original['span']
SQUARE = ((0, 1, 1), (144999922, -1, -1), (10526116, 1, -1), (134486102, -1, 1))
LINE = (0, 1, 5, 6, 8, 9, 11, 14, 15, 21, 22, 23, 25, 26, 27, 32, 35, 2, 3)
COLUMNS = (1, 2, 4, 8, 1, 14, 8, 11, 7, 4, 2, 14, 11, 7, 2, 7, 11, 0, 0)
GENERATORS = (448512, 270343, 53262, 18461, 106533, 14410, 2219, 6517, 1930, 627)
SHIFT = 35


def syndrome(w):
    result = 0
    for j, column in enumerate(COLUMNS):
        if (w >> j) & 1:
            result ^= column
    return result


def project(w):
    return sum(((w >> j) & 1) << i for i, j in enumerate(LINE))


def sign_code():
    code = span(GENERATORS)
    require(len(code) == 1024 and all(0 <= w < 1 << 19 for w in code), 'line rank or width')
    require(min(w.bit_count() for w in code if w) == 5, 'line distance')
    return [w ^ SHIFT for w in code]


def verify():
    data = json.loads((prior['PARENT'] / 'dense.json').read_text())
    dense = original['orthogonal_banks'](38, dict(data, square=SQUARE))
    full = original['supports40']()
    octads = original['supports'](38, full)
    count, pairs = original['check_sparse'](38, octads)
    order = list(LINE) + sorted(set(range(38)) - set(LINE))
    require(len(LINE) == len(COLUMNS) == 19 and sorted(order) == list(range(38)), 'axis order')
    support = prior['mask'](LINE)
    require(support < 1 << 36, 'body coordinates only')
    require(all(sum(order[j] in LINE for j in u) <= 6 for u in octads), 'line overlap')
    require(4 * 6**2 <= 19*8 and 4 * (2*2)**2 <= 19*8, 'line vs sparse')

    # Every dense projection has syndrome zero by linearity. A line word
    # differs from it in at least three positions, since one or two columns
    # (including the two zero columns) cannot sum to the target syndrome.
    projected = [project(w) for w in data['generators']]
    require(len(span(w & ((1 << 17) - 1) for w in projected)) == 1 << 13, 'projection rank')
    require(COLUMNS[-2:] == (0, 0) and len(span(COLUMNS)) == 16, 'parity equations')
    require(all(syndrome(w) == 0 for w in projected), 'dense projections')
    require(all(syndrome(project(w)) == 0 for w, _, _ in SQUARE), 'square projections')
    words = sign_code()
    require(all(syndrome(w) == 13 for w in words), 'line syndrome')
    require(13 not in {a ^ b for a in COLUMNS for b in COLUMNS}, 'distance to dense words')
    require(4*(19 - 2*3)**2 <= 19*40, 'dense interface')
    rows = [(support, prior['scatter'](w, LINE)) for w in words]
    added = prior['check_line'](LINE, rows, 19)
    size = dense + 128*count + 4*pairs + added
    require(size == 711036, 'total population')
    return dict(dimension=38, dense=dense, full_supports=count, root_edges=pairs,
                partial_points=0, star_banks=0, line_points=added, lower_bound=size,
                comparison=710652, gain=size-710652)


if __name__ == '__main__':
    claim = verify()
    require([claim] == json.loads((HERE / 'claims.json').read_text()), 'ledger')
    print(f"PASS 38D  {claim['lower_bound']:,} points  (+{claim['gain']:,})")
