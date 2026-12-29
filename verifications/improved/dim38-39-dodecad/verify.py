"""Reconstruct the 38D square and 39D octahedron over a QR48 dodecad."""
import argparse
import json
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROJECTIVE = HERE.parent / 'dim38-40-two-projective-lines' / 'verify.py'
MARKS = (3, 6, 7, 8, 9, 13, 14, 16, 32, 34, 37, 44)
BASE = {38: 711036, 39: 951700}
# The first half of each list represents one point on each axis.
# The other half has complementary four-bit centers and opposite heads.
FRAMES = {
    38: (5, ((6, 8), (-8, 6))),
    39: (3, ((-2, 4, 4), (4, -2, 4), (4, 4, -2))),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def inner(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def span(basis):
    rows = [0]
    for v in basis:
        rows += [x ^ v for x in rows]
    return rows


def project(x, positions):
    return sum(((x >> i) & 1) << j for j, i in enumerate(positions))


def qr48():
    residues = {j*j % 47 for j in range(1, 47)}
    pivots = {}
    for shift in range(47):
        word = (1 << 47) | sum(1 << ((i+shift) % 47) for i in residues)
        while word:
            j = word.bit_length()-1
            if j not in pivots:
                pivots[j] = word
                break
            word ^= pivots[j]
    require(len(pivots) == 24, 'QR48 rank')
    return list(pivots.values())


def shorten():
    """Eliminate on the 12 marked coordinates, retaining the 36-bit bodies."""
    unmarked = sorted(set(range(48)) - set(MARKS))
    require(len(unmarked) == 36, 'dodecad size')
    section, kernel = {}, []
    for row in qr48():
        a = project(row, MARKS)
        b = project(row, unmarked)
        require(a.bit_count() % 2 == 0, 'odd projection')
        while a:
            j = a.bit_length()-1
            if j not in section:
                section[j] = a, b
                break
            m, v = section[j]
            a ^= m
            b ^= v
        if not a:
            kernel.append(b)
    require(len(section) == 11 and len(kernel) == 13, 'shortening ranks')
    code = span(kernel)
    require(len(set(code)) == 8192, 'kernel population')
    require(min(w.bit_count() for w in code[1:]) == 12, 'kernel distance')

    def lift(mark):
        body = 0
        while mark:
            m, v = section[mark.bit_length()-1]
            mark ^= m
            body ^= v
        return body

    require(lift(4095) in set(code), 'the marked word belongs to QR48')
    return code, lift


def dense(dim, code, lift):
    scale, axes = FRAMES[dim]
    k = len(axes)
    require(k == dim-36 and all(len(h) == k for h in axes), 'head dimension')
    for i, x in enumerate(axes):
        for j, y in enumerate(axes):
            require(inner(x, y) == (4*scale**2 if i == j else 0), 'head frame')
    centers = [1 << i for i in range(k)]
    centers += [15 ^ x for x in centers]
    heads = axes + tuple(tuple(-v for v in a) for a in axes)
    assigned = {}
    for i, c in enumerate(centers):
        for j in range(12):
            assigned.setdefault(c ^ (1 << j), i)
    require(len(assigned) == {38: 40, 39: 56}[dim], 'distinct marks')
    items = [(m, lift(m), heads[i]) for m, i in assigned.items()]
    # Compute actual minima in the 36-bit translates. The design proof
    # using the QR48 minimum distance is not needed for this test.
    distances = {}
    for (m, b, x), (n, c, y) in combinations(items, 2):
        key = b ^ c
        if key not in distances:
            distances[key] = min((key ^ w).bit_count() for w in code)
        d = distances[key]
        require(d >= 12 - (m ^ n).bit_count(), 'projected distance')
        require((36 - 2*d)*scale**2 + inner(x, y) <= 20*scale**2, 'dense product')
    for h in heads:
        values = sorted([scale]*36 + list(map(abs, h)), reverse=True)
        require(sum(values[:8])**2 <= 80*scale**2, 'octad versus signs')
        require((2*sum(values[:2]))**2 <= 80*scale**2, 'root versus signs')
    return scale, items


def export(path, dim, scale, code, items, sets):
    """Write all coordinates as signed bytes in a common integer scale."""
    path.mkdir(parents=True, exist_ok=True)
    with (path / f'd{dim}.bin').open('wb') as out:
        for _, b, head in items:
            tail = bytes(x % 256 for x in head)
            for w in code:
                x = b ^ w
                out.write(bytes((-scale if x >> j & 1 else scale) % 256
                                for j in range(36)) + tail)
        for support in sorted(sets):
            for mask in range(128):
                v = bytearray(dim)
                signs = mask + ((mask.bit_count() % 2) << 7)
                for j, i in enumerate(support):
                    v[i] = (-scale if signs >> j & 1 else scale) % 256
                out.write(v)
        for i, j in combinations(range(dim), 2):
            for mask in range(4):
                v = bytearray(dim)
                v[i] = (-2*scale if mask & 1 else 2*scale) % 256
                v[j] = (-2*scale if mask & 2 else 2*scale) % 256
                out.write(v)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='directory for the signed byte files')
    args = parser.parse_args()
    geometry = run_path(str(PROJECTIVE))
    full = geometry['supports40']()
    code, lift = shorten()
    ledger = []
    for dim, previous in BASE.items():
        scale, items = dense(dim, code, lift)
        supports = geometry['supports'](dim, full)
        count, pairs = geometry['check_sparse'](dim, supports)
        require(pairs == comb(dim, 2), 'root count')
        n = len(code)*len(items) + 128*count + 4*pairs
        ledger.append(dict(dimension=dim, translates=len(items), dense=len(code)*len(items),
                           octads=count, roots=4*pairs, comparison=previous,
                           lower_bound=n, gain=n-previous))
        if args.export:
            export(args.export, dim, scale, code, items, supports)
    require(ledger == json.loads((HERE / 'claims.json').read_text()), 'claims')
    for row in ledger:
        print('{dimension}D verified {lower_bound:,} points (+{gain:,})'.format(**row))


if __name__ == '__main__':
    main()
