"""Parity constraints for a larger signed dodecacode. Python 3.10+."""
from base64 import b64decode
from collections import Counter, defaultdict
from functools import reduce
from hashlib import sha256
from itertools import combinations, product
import json
from operator import xor
from pathlib import Path
from struct import unpack_from
import zlib

HERE = Path(__file__).resolve().parent
OLD = 'dim92-96-shifted-dodecacode-outer-extension'
PARENT = 'dim89-96-heads-and-rows'
MONO = ('dim94-95-coordinate-aligned-dodecad-fibres', 'dim96-adapted-dodecad-fibres')
MIXED = ('dim94-95-mixed-tetrad-axis-sign-fibres', 'dim96-mixed-tetrad-row-alphabet-repack')
SHORT = 'dim94-95-matching-row-append'
wt = int.bit_count


def read_inputs():
    data = {}
    for line in (HERE / 'inputs.sha256').read_text().splitlines():
        digest, name = line.split()
        raw = (HERE.parent / name).read_bytes()
        assert sha256(raw).hexdigest() == digest, name
        data[name] = raw
    return data


def span(rows):
    words = [0]
    for v in rows:
        words += [w ^ v for w in words]
    assert len(set(words)) == len(words)
    return words


def positions(v):
    while v:
        yield (v & -v).bit_length() - 1
        v &= v - 1


def support(w):
    return sum(bool(w >> (2*i) & 3) << i for i in range(12))


D = span(sum(int(v) << (2*((i+j) % 12)) for i, v in enumerate('210100100101'))
         for j in range(12))


def syndrome(word, columns):
    return reduce(xor, (columns[i] for i in positions(word)), 0)


def complete(rows):
    """Complete an ordered list of prescribed odd parities to a Hamming check."""
    r = len(rows)
    assert r <= 4 and all(0 < z < 4096 for z in rows)
    # For each prefix use the smallest unused nonzero column.
    used = []
    for i in range(12):
        prefix = sum(((z >> i) & 1) << j for j, z in enumerate(rows))
        candidates = [c for c in range(1, 16) if c % (1 << r) == prefix and c not in used]
        assert candidates
        used.append(candidates[0])
    assert len(set(used)) == 12 and 0 not in used
    target = (1 << r) - 1
    bank = [u for u in range(4096) if syndrome(u, used) == target]
    assert len(bank) == 256
    assert all(all(wt(z & u) % 2 for z in rows) for u in bank)
    return bank


def inner(record):
    shift = record['shift']
    columns = record['columns']
    checks = record['checks']
    assert shift == 111 and len(columns) == 12 and all(0 <= c < 32 for c in columns)
    assert len(checks) == 32 and len(D) == 4096 and min(wt(support(w)) for w in D[1:]) == 6
    new_signs = span(record['sign_generators'])
    assert len(new_signs) == 32 and max(new_signs) < 4096 and min(new_signs) == 0
    assert min(map(wt, new_signs[1:])) >= 3
    labels = [syndrome(i, columns) for i in range(4096)]
    assert Counter(labels) == {j: 128 for j in range(32)}
    extra = [i for i in range(4096) if labels[i] == 0]
    banks = [complete(rows) for rows in checks]
    # Precompute all 4096 differences. Test every old-new axis pair.
    equal = [4095 ^ support(w ^ shift) for w in D]
    assert Counter(12-wt(m) for m in equal if wt(m) > 6) == {4: 15, 5: 48}
    dangerous = set()
    for i, group in enumerate(labels):
        for j in extra:
            if wt(equal[i ^ j]) > 6:
                dangerous.add((group, equal[i ^ j]))
    assert len(dangerous) == 63
    # Compare literal sign projections, even if a different check would suffice.
    for group, mask in dangerous:
        assert wt(mask) <= 8
        forbidden = {x & mask for x in banks[group]}
        assert all((u & mask) not in forbidden for u in new_signs)
    return shift, len(extra) * len(new_signs)


def geometry():
    frames = [[tuple(2*((j == a) + s*(j == b)) for j in range(4))
               for a, b in pairs for s in (-1, 1)]
              for pairs in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))]
    triality = list(product((-1, 1), repeat=4))
    triality += [tuple(2*s*(i == j) for j in range(4)) for i in range(4) for s in (-1, 1)]
    def dot(u, v):
        return sum(a*b for a, b in zip(u, v))
    for f in frames:
        assert all(dot(x, x) == 8 for x in f)
        assert all(dot(x, y) == 0 for x, y in combinations(f, 2))
        assert all(abs(dot(x, y)) <= 4 for x, y in product(f, triality))
    for f, g in combinations(frames, 2):
        assert all(abs(dot(x, y)) == 4 for x, y in product(f, g))
    assert 12*8 == 96 and 12*4 == 48 and 4*48**2 == 96**2
    assert 6*4*2 == 48 and 4**2 * 48 < 48**2
    assert 6*4 == 12*2 == 24 and 4*24**2 == 24*96


def phase_table(t):
    """The predecessor numbers quotient coordinates by increasing free bit."""
    kept = [j for j in range(12) if j // 4 != t]
    def proj(w):
        return sum(((w >> (2*j)) & 3) << (2*i) for i, j in enumerate(kept))
    words = {proj(w) for w in D}
    assert len(words) == 4096
    table = [-1] * 65536
    reps, minima = [], []
    for rep in range(65536):
        if table[rep] >= 0:
            continue
        index = len(reps)
        reps.append(rep)
        minima.append(min(wt(support(rep ^ w)) for w in words))
        for w in words:
            table[rep ^ w] = index
    assert len(reps) == 16 and all(table[a ^ b] == i ^ j for i, a in enumerate(reps)
                                   for j, b in enumerate(reps))
    return lambda x: table[proj(x)], minima


def golay(data):
    matrix = json.loads(data[OLD+'/z8_generator.json'])['generator']
    words = span(sum((x & 1) << j for j, x in enumerate(row)) for row in matrix)
    assert Counter(map(wt, words)) == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}
    octads = defaultdict(list)
    for w in words:
        if wt(w) == 8:
            for p in combinations(positions(w), 4):
                octads[sum(1 << i for i in p)].append(w)
    return words, octads


def tetrads(mode):
    a, b = mode
    return a & ~b, b & ~a, a & b


def phase(parts, t, octads):
    a, b = parts[(t+1) % 3], parts[(t+2) % 3]
    options = sorted(w ^ a for w in octads[a] if not (w ^ a) & (a | b))
    assert len(options) == 4
    values = (0, 5, 9, 12) if t == 1 else (0, 5, 10, 15)
    return values[options.index(parts[t])]


def monochrome(raw, shortened):
    buf = zlib.decompress(b64decode(raw))
    n, = unpack_from('<H', buf)
    pos = 2
    for _ in range(n):
        m, t, length = unpack_from('<IBH', buf, pos)
        pos += 7
        assert t in (1, 2, 3) and wt(m) == 12 and length
        for _ in range(length):
            word, = unpack_from('<I', buf, pos)
            pos += 4
            if shortened and word & (1 << 28):
                pos += buf[pos] + 1
        yield m if t & 1 else 0, m if t & 2 else 0
    assert pos == len(buf)


def short_modes(raw):
    for line in raw.splitlines():
        m, tags = map(int, line.split())
        a = b = 0
        for i in positions(m):
            tag = 1 + tags % 3
            a |= (tag & 1) << i
            b |= (tag >> 1) << i
            tags //= 3
        assert not tags and wt(m) in (4, 6, 7)
        yield a, b, wt(m)


def cap(x, y):
    a, b = x
    c, d = y
    shared = (a | b) & (c | d)
    return wt(shared) + wt(shared & ~((a ^ c) | (b ^ d)))


def outer(data, idx, shift, words, octads, tables):
    manifest = json.loads(data[OLD+'/shifted_patterns.json'])[idx+1]
    mask = manifest['mask']
    assert mask == (3, 0)[idx]
    codes = [int(x, 36) for x in manifest['patterns'].split(',')]
    modes = [(words[v % 4096], words[v // 4096]) for v in codes]
    assert len(set(modes)) == len(modes) == (1064, 2970)[idx]
    assert all(wt(a | b) == 12 and not mask & (a | b) for a, b in modes)
    parts = [tetrads(mode) for mode in modes]
    mixed = {i for i, t in enumerate(parts) if list(map(wt, t)) == [4]*3}
    mono = list(monochrome(data[MONO[idx]+'/witness.b64'], idx == 0))
    later = [tuple(map(int, row.split()[:2]))
             for row in data[MIXED[idx]+'/witness.txt'].splitlines()]
    assert len(later) == (6, 27)[idx]
    short = list(short_modes(data[SHORT+'/witness.txt'])) if idx == 0 else []
    assert len(short) == (85, 0)[idx]
    for i in mixed:
        assert all(cap(modes[i], z) <= 12 for z in mono)
        assert all(cap(modes[i], (a, b))**2 <= 12*w for a, b, w in short)
    # A later mixed fibre may require the original, unaltered Hamming signs.
    eligible = {i for i in mixed if all(cap(modes[i], z) <= 12 for z in later)}
    edges = defaultdict(list)
    for i, j in combinations(range(len(modes)), 2):
        a, b = modes[i]
        c, d = modes[j]
        if wt((a ^ c) | (b ^ d)) >= 12:
            continue
        assert i in mixed and j in mixed and wt((a | b) & (c | d)) == 8
        t, = [k for k in range(3) if parts[i][k] != parts[j][k]]
        delta = phase(parts[i], t, octads) ^ phase(parts[j], t, octads)
        assert tables[t][1][delta] >= 2
        edges[i].append((j, t, delta))
        edges[j].append((i, t, delta))
    assert sum(map(len, edges.values())) == 2*(143, 518)[idx]

    # The dodecacode is cyclic. Rotate the signs together with the axes.
    rotations = []
    for k in range(3):
        v = shift << (8*k)
        rotations.append(tuple(f(v) for f, _ in tables))
    assert all(r.count(0) == 2 for r in rotations)
    # When all rotations fail, move both axis lists by the same translation.
    moves = [0, 87, 174, 186, 213, 2339, 8912]
    assigned = [[(0, 0, 0)]] * len(modes)
    counts, moved = [0, 0, 0], []
    for i in sorted(eligible):
        candidates = sorted(range(3), key=lambda k: sum(bool(rotations[k][t])
                            for j, t, delta in edges[i]))
        for move, k in product(moves, candidates):
            pair = [tuple(f(w) for f, _ in tables) for w in (move, move ^ (shift << (8*k)))]
            if all(tables[t][1][delta ^ x[t] ^ y[t]] >= 2
                   for j, t, delta in edges[i] for x, y in product(pair, assigned[j])):
                assigned[i] = pair
                counts[k] += 1
                if move:
                    moved.append([i, move])
                break
    # Check every combination again on the final, simultaneous assignment.
    for i in edges:
        for j, t, delta in edges[i]:
            for x, y in product(assigned[i], assigned[j]):
                assert tables[t][1][delta ^ x[t] ^ y[t]] >= 2
    assert sum(counts) == sum(len(s) == 2 for s in assigned)
    return dict(modes=len(modes), mixed=len(mixed), eligible=len(eligible),
                rotations=counts, moved=moved, changed=sum(counts))


def replay():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    data = read_inputs()
    geometry()
    record, = json.loads((HERE/'guards.json').read_text())
    shift, per_mode = inner(record)
    assert per_mode == 4096
    words, octads = golay(data)
    tables = [phase_table(t) for t in range(3)]
    groups = [outer(data, k, shift, words, octads, tables) for k in range(2)]
    prior = {r['dimension']: r['lower_bound'] for r in json.loads(data[PARENT+'/claims.json'])}
    result = []
    for d in (94, 95, 96):
        row = groups[int(d == 96)]
        gain = per_mode * row['changed']
        result.append(dict(dimension=d, comparison=prior[d], **row, per_mode=per_mode,
                           gain=gain, lower_bound=prior[d]+gain))
    return result


if __name__ == '__main__':
    rows = replay()
    assert rows == json.loads((HERE/'claims.json').read_text())
    for r in rows:
        print(r['dimension'], r['lower_bound'], 'gain', r['gain'], 'blocks', r['changed'])
    print('All checks passed for 94–96D.')
