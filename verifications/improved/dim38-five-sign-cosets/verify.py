"""Rebuild the 38D packing and check every type of pair with integers."""
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
prior = run_path(str(HERE.parent / 'dim38-40-projective-sign-layers' / 'verify.py'))
original = prior['original']
require = original['require']
span = original['span']

# Local bit order in the auxiliary length-20 even code.
GENERATORS = (956419, 177669, 69132, 7703, 19523, 49797, 1458)
SHIFTS = (0, 739, 972, 10531, 10826)
PARTS = (66571993088, 302007313, 67306208)


def sign_code():
    kernel = span(GENERATORS)
    require(len(kernel) == 128, 'kernel rank')
    words = [x ^ t for x in kernel for t in SHIFTS]
    blocks = (31, 63 << 5, 127 << 11, 3 << 18)
    require(all(0 <= x < 1 << 20 and all((x & b).bit_count() % 2 == 0 for b in blocks)
                for x in words), 'block parities')
    # A difference between any two cosets runs over a translate of the kernel.
    for i, t in enumerate(SHIFTS):
        for j in range(i + 1):
            for x in kernel:
                if i != j or x:
                    require((t ^ SHIFTS[j] ^ x).bit_count() >= 6, 'coset distance')
    # Delete bit 19. Toggle one bit of each of the first three blocks.
    return [(x & ((1 << 19) - 1)) ^ 1 ^ (1 << 5) ^ (1 << 11) for x in words]


def verify():
    data = json.loads((prior['PARENT'] / 'dense.json').read_text())
    square = prior['SQUARE']
    dense = original['orthogonal_banks'](38, dict(data, square=square))
    full = original['supports40']()
    octads = original['supports'](38, full)
    count, pairs = original['check_sparse'](38, octads)

    prior['check_parities'](PARTS, data, square)
    require([h.bit_count() for h in PARTS] == [5, 6, 7], 'parity block lengths')
    line = [j for h in PARTS for j in prior['axes'](h)] + [1]
    order = line + sorted(set(range(38)) - set(line))
    require(len(line) == 19 and sorted(order) == list(range(38)), 'axis permutation')
    support = prior['mask'](line)
    require(support < 1 << 36, 'body coordinates only')
    rows = [(support, prior['scatter'](w, line)) for w in sign_code()]
    added = prior['check_line'](line, rows, 19)
    require(added == 640, 'line population')
    require(all(prior['parity'](s & h) for _, s in rows for h in PARTS), 'odd signs')
    # At least three mismatches with each dense row, at most six common
    # entries with each octad and at most two entries of magnitude two per root.
    require(4 * (19 - 2*3)**2 <= 19*40, 'line vs dense')
    require(all(sum(order[j] in line for j in u) <= 6 for u in octads), 'line overlap')
    require(4 * 6**2 <= 19*8 and 4 * (2*2)**2 <= 19*8, 'line vs sparse')

    base = dense + 128*count + 4*pairs
    old = prior['verify'](38, data, full)
    require(old['lower_bound'] == base + 512 == 710524, 'preceding bound')
    return dict(dimension=38, dense=dense, full_supports=count, root_edges=pairs,
                partial_points=0, star_banks=0, line_points=added, lower_bound=base+added,
                comparison=old['lower_bound'], gain=added-old['line_points'])


if __name__ == '__main__':
    claim = verify()
    require([claim] == json.loads((HERE / 'claims.json').read_text()), 'population ledger')
    print(f"PASS 38D  {claim['lower_bound']:,} points  (+{claim['gain']:,})")
