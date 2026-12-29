"""Exact replay of the binary projections and affine sign codes in 59–68D."""
import gzip
import json
import os
import runpy
import shlex
import struct
import subprocess
import tempfile
from collections import Counter
from itertools import combinations, product
from pathlib import Path

from sympy import Rational as Q, sqrt

if not __debug__:
    raise RuntimeError("Enable assertions for the certificate.")
HERE = Path(__file__).resolve().parent
SIB = HERE.parent
FULL = (1 << 64) - 1
BITS = (0, 20, 41, 61, 3, 23, 42, 62)
TAGS = (2422, 5073, 6823)
AUX = (24246, 242754, 960214)
PREV = [57314009, 86423592, 122604210, 173733268, 234222852,
        423994112, 429784834, 437862150, 454699272, 487243034]


def bits(x):
    while x:
        yield (x & -x).bit_length() - 1
        x &= x - 1


def mask(sites):
    return sum(1 << i for i in sites)


def mono(m):
    return mask(i for i in range(64) if i & m == m)


RM = [mono(i) for i in range(64) if i.bit_count() <= 2]
CUBIC = [mono(i) for i in range(64) if i.bit_count() == 3]
LABELS = list(map(int, (SIB / 'dim62-67-rm2-cubic-cosets' / 'witness.txt').read_text().split()))


def evaluate(a):
    assert 0 <= a < 2**20
    y = 0
    for j in bits(a):
        y ^= CUBIC[j]
    return y


def insert(piv, x, rhs):
    """Add an affine check. Return false on an inconsistent equation."""
    while x:
        i = x.bit_length() - 1
        if i not in piv:
            piv[i] = (x, rhs)
            return True
        z, b = piv[i]
        x, rhs = x ^ z, rhs ^ b
    return rhs == 0


def basis(rows):
    p = {}
    for x in rows:
        assert insert(p, x, 0)
    return [x for x, _ in p.values()]


SPACE = basis(RM + list(map(evaluate, LABELS)))


def sign_code(x, eq, parity):
    """Complete an arbitrary consistent check space to distance four."""
    p = {}
    assert insert(p, x, parity)
    for z, rhs in eq:
        assert insert(p, z, rhs)
    groups = {}
    for j in bits(x):
        key = tuple((w >> j) & 1 for w, _ in p.values())
        groups.setdefault(key, []).append(j)
    # A two-site error survives precisely within one equal-column class.
    largest = max(map(len, groups.values()))
    for t in range((largest - 1).bit_length()):
        w = mask(j for group in groups.values() for k, j in enumerate(group) if k >> t & 1)
        assert insert(p, w, 0)
    assert len({tuple((w >> j) & 1 for w, _ in p.values()) for j in bits(x)}) == 16
    return p


def permitted(d, z):
    if d == 59:
        return z not in [(0, -1, -1), (0, -1, 1), (0, 1, -1), (1, -1, 0)]
    return True


def count_signs(p, x, mode):
    """Intersect the actual affine code with the retained tail patterns."""
    if mode == 'line':
        q = p.copy()
        ok = insert(q, 3 << 64, 0)
        return (1 << (16 - len(q))) if ok else 0
    if mode not in (59, 60):
        return 1 << (16 - len(p))
    marks = axes(mode)
    hits = [j for j in marks if (x >> j) & 1]
    if len(hits) == 3:
        patterns = [(1,) * 3]
    elif mode == 59 and len(hits) == 2:
        patterns = product([1, -1], repeat=2)
    else:
        return 1 << (16 - len(p))
    total = 0
    for values in patterns:
        y = dict(zip(hits, values))
        if not permitted(mode, tuple(y.get(j, 0) for j in marks)):
            continue
        q = p.copy()
        if all(insert(q, 1 << j, int(y[j] < 0)) for j in hits):
            total += 1 << (16 - len(q))
    return total


def axes(d):
    return {59: (62, 42, 23), 60: (3, 23, 42, 62), 61: (61,),
            62: (41, 61), 63: (20,)}[d]


def load_banks(key, d, jobs, tagged=False):
    """Decode shared parity checks with indices local to this file."""
    data = gzip.decompress((HERE / (key + '.gz')).read_bytes())
    masks, equations = [], []
    offset = edges = 0
    while offset < len(data):
        x, n = struct.unpack_from('<QH', data, offset)
        offset += 10
        assert x.bit_count() == (14 if tagged else 16)
        assert not (x & mask(BITS[:max(0, 64 - d)]))
        assert not any((x & a).bit_count() & 1 for a in SPACE)
        support = x | ((3 << 64) if tagged else 0)
        sites = list(bits(support))
        seen, new = set(), []
        for _ in range(n):
            i, code, parity = struct.unpack_from('<HHB', data, offset)
            offset += 5
            assert i < len(masks) and i not in seen and parity in (0, 1)
            assert code.bit_count() == 8
            z = mask(sites[j] for j in bits(code))
            intersection = (masks[i] & x) | ((3 << 64) if tagged else 0)
            assert 9 <= intersection.bit_count() <= 10 and z & intersection == z
            seen.add(i)
            new.append((z, parity))
            equations[i].append((z, 1 - parity))
        masks.append(x)
        equations.append(new)
        edges += n
    assert len(masks) == len(set(masks)) and masks
    jobs.append((masks, [], 6 if tagged else 8, 8 if tagged else 10, edges))
    hist = Counter()
    line = 0
    for w, eq in zip(masks, equations):
        x = w | ((3 << 64) if tagged else 0)
        p = sign_code(x, eq, int(d < 64))
        hist[len(p)] += 1
        line += count_signs(p, x, 'line' if tagged else d)
    full = sum(k * (1 << (16 - r)) for r, k in hist.items())
    print(key, len(masks), 'supports,', edges, 'guards,', line, 'retained, ranks', dict(sorted(hist.items())))
    return masks, full, line


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def gate(z, n, m):
    assert z <= 0 or 4*z*z <= n*m, (z, n, m)


def heads(d):
    """Signs on marked positions in BITS order, physical heads in axes(d) order."""
    if d == 63:
        return [(0, (sqrt(2),)), (3, (-sqrt(2),))]
    if d == 62:
        h = [(2, 0), (1, sqrt(3)), (-1, sqrt(3)), (-2, 0), (-1, -sqrt(3)), (1, -sqrt(3))]
        return [((j & 1) + 2*(j & 6), x) for j, x in zip((0, 1, 3, 7, 6, 4), h)]
    if d == 61:
        return [(0, (Q(1, 2),)), (1, (2,)), (8, (Q(-1, 2),)), (9, (-2,))]
    k = d - 56
    position = {i+1: i for i in range(k)}
    position.update({-i-1: BITS.index(j) for i, j in enumerate(axes(d))})
    rows = []
    for i, j in combinations(range(k), 2):
        for a, b in product((-1, 1), repeat=2):
            rows.append(((a*(i+1), b*(j+1)),
                         tuple(2*a*(r == i) + 2*b*(r == j) for r in range(k))))
    if d == 60:
        for i in range(k):
            for a in (-1, 1):
                rows.append(((a*(i+1),), tuple(a*(r == i) for r in range(k))))
        rows.append(((), (1, 0, 0, 0)))
    else:
        rows.extend([((-1,), (Q(-11, 10), 0, 0)), ((1,), (Q(182, 100), 0, Q(2, 5))),
                     ((), (Q(3, 4), 0, 0))])
        for a in (-1, 1):
            rows += [((2*a,), (Q(225, 1000), a*Q(149, 100), 0)),
                     ((3*a,), (Q(225, 1000), 0, a*Q(149, 100)))]
            for b in (-1, 1):
                rows.append(((-1, 2*a, 3*b),
                             (Q(-131 if b == 1 else -130, 100), a*Q(13, 10), b*Q(13, 10))))
    return [(mask(position[i] for i in l), x) for l, x in rows]


def spikes(d):
    if d == 59:
        return [(1 + (2 if a > 0 else 64) + (4 if b > 0 else 32),
                 (1, a, b), Q(547, 100)) for a, b in product((-1, 1), repeat=2)]
    if d == 60:
        return []
    if d == 61:
        return [(11, (Q(-7, 4),), Q(29, 5)), (3, (Q(7, 4),), Q(29, 5)),
                (10, (Q(-3, 5),), Q(43, 8))]
    if d == 62:
        return [(2, (1, Q(1, 2)), Q(117, 20)),
                (3, (Q(3, 4), Q(5, 4)), Q(107, 20)),
                (14, (Q(-3, 4), Q(-5, 4)), Q(107, 20)),
                (10, (Q(3, 4), Q(-5, 4)), Q(107, 20))]
    return [(1, (1,), Q(51, 10)), (2, (-1,), Q(51, 10))]


def project(w, sites):
    return sum(((w >> j) & 1) << i for i, j in enumerate(sites))


def geometry(d, dg):
    marks = BITS[:8 if d <= 60 else 4 if d <= 62 else 2]
    n = 64 - len(marks)
    k = d - n
    ordinary = [(l, x, 1) for l, x in heads(d)]
    donors = spikes(d)
    all_rows = ordinary + donors
    assert len({l for l, _, _ in all_rows}) == len(all_rows)
    assert all(0 <= l < 1 << len(marks) and len(h) == k for l, h, _ in all_rows)
    restricted = basis(project(v, marks) for v in RM)
    image = [0]
    for v in restricted:
        image += [w ^ v for w in image]
    classes = Counter(u ^ project(evaluate(a), marks) for u in image for a in LABELS)
    dense = sum(classes[l] << (22 - len(restricted)) for l, _, _ in ordinary)

    # Each separate spike site gets a disjoint translate of DG.
    extra = 0
    if donors:
        choices = [(a, 0) for a in LABELS]
        if d == 59:
            odd = [a for a in LABELS if project(evaluate(a), marks).bit_count() % 2]
            shifts = [0, mono(3), mono(5), mono(6)]
            choices = [(a, b) for b in shifts for a in odd]
        assert len(choices) >= n
        seen = {}
        q, aff = dg
        words = Counter(project(v, marks) for v in q)
        affine = Counter(project(v, marks) for v in aff)
        for a, b in choices[:n]:
            assert b in set(RM) | {0}
            qq = {u ^ b for u in q}
            old = seen.setdefault(a, set())
            assert not (old & qq)
            old.update(qq)
            t = project(evaluate(a) ^ b, marks)
            for l, _, _ in donors:
                extra += sum(w * affine[l ^ t ^ v] for v, w in words.items())

    for l, x, a in all_rows:
        N = n - 1 + a*a + dot(x, x)
        for r, y, b in all_rows:
            M = n - 1 + b*b + dot(y, y)
            z = 2*(l ^ r).bit_count() + dot(x, y)
            # Distinct unpunctured words. For two spikes this first test
            # covers different spike sites. Same-site distance is at least 24.
            gate(n - 32 + z + a + b - 2, N, M)
            if a != 1 and b != 1:
                gate(n - 48 + z + a*b - 1, N, M)
        for z in product((-1, 0, 1), repeat=k):
            c = sum(map(abs, z))
            if d <= 60 and c == 3 and -1 in z:
                continue
            if not permitted(d, z):
                continue
            mismatch = sum(s * (1 - 2*((l >> marks.index(j)) & 1)) < 0
                           for j, s in zip(axes(d), z))
            # Parent sign parity on the support is even. Sparse parity is odd.
            body = 16 - c + a - 1 - 2 * (1 - mismatch % 2)
            gate(body + dot(z, x), 16, N)
        for c in range(k + 1):
            bound = 4 - c + a - 1 + sum(sorted(map(abs, x), reverse=True)[:c])
            gate(bound, 4, N)
        gate(max(map(abs, x)), 1, N)
        if not donors:
            gate(a, 1, N)
    return dense, extra, 2 * (d if not donors else k)


def planes(d):
    # The fourth point is determined by the other three. All signs are used.
    sites = set(range(64)) - set(BITS[:64 - d])
    count = sum((a ^ b ^ c) in sites for a, b, c in combinations(sites, 3))
    assert count % 4 == 0
    return 16 * (count // 4)


def upper_geometry(d, dg, tags):
    # The signed unit body and the sparse zero-tail stock live in 64D.
    # A profile is a tuple of multipliers on one group, followed by its tail.
    if d == 64:
        a, b = Q(28, 5), Q(29, 20)
        profile = [((-a, b), ()), ((b, -a), ())]
        groups = [((2*i, 2*i+1), i) for i in range(32)]
    else:
        raw = [(-558229, 105952, 154047, 40547),
               (160809, -557420, 100000, 40547),
               (103127, 157232, -557870, -40547)]
        profile = [(tuple(Q(x, 100000) for x in row[:3]),
                    (Q(row[3], 100000),)*2 + (0,)*(d-66)) for row in raw]
        groups = [((3*i, 3*i+1, 3*i+2), i) for i in range(21)]
    coords = [j for g, _ in groups for j in g]
    assert len(coords) == len(set(coords)) and max(coords) < 64
    assert len({i for g, i in groups}) == len(groups) <= len(LABELS)
    q, aff = dg
    count = len(groups)*len(q)*len(aff)*(len(profile)-1)
    def norm(x, t):
        return 64 - len(x) + dot(x, x) + dot(t, t)
    def cost(x):
        return sum(abs(u - 1) for u in x)
    for i, (x, t) in enumerate(profile):
        N = norm(x, t)
        gate(32 + cost(x), N, 64)
        gate(4 + sum(abs(v)-1 for v in x), N, 4)
        if t:
            assert 4 * dot(t, t) <= N
        for j, (y, u) in enumerate(profile):
            M = norm(y, u)
            if i != j:
                gate(64 - len(x) + dot(x, y) + dot(t, u), N, M)
            # The old sign on either marked coordinate may be reversed.
            gate(16 + sum(abs(a*b - 1) for a, b in zip(x, y)) + dot(t, u), N, M)
            gate(32 + cost(x) + cost(y) + dot(t, u), N, M)
        assert all(abs(v) >= 1 for v in x) and sum(1 for v in x if v < 0) == 1
        for taken in product((False, True), repeat=len(x)):
            inc = sum(abs(v) - 1 for v, take in zip(x, taken) if take)
            penalty = 2 * any(v < 0 and take for v, take in zip(x, taken))
            gate(16 + inc - penalty, 16, N)
            if t:
                # Equal tail signs force even body parity. In 65/66D only
                # equal signs survive. In 67/68D opposite signs are allowed
                # but their product with the (t,t,0,0) tail is at most |t|.
                if d >= 67:
                    gate(14 + inc + abs(t[0]), 16, N)
                gate(14 + inc - penalty + 2*abs(t[0]), 16, N)

    if d < 67:
        return count
    # Extra DG translates, one per selected directed tail. All body distances
    # to the parent are >=14, distances across these translates >=16.
    multipliers = Q(31, 10)
    used = {}
    new = []
    for pair, label in tags:
        for sign in (-1, 1):
            if pair == 3 and sign == 1:
                continue
            a = 24246 if sign == -1 else (960214 if pair == 12 else 242754)
            v = evaluate(a)
            for color in LABELS:
                assert not (v & evaluate(color)).bit_count() % 2
            # Full parity is even on every attached support. Force a mismatch
            # whenever this pair of tail coordinates agrees with the support.
            assert ((v & evaluate(label)).bit_count() + (sign < 0)) % 2 == 1
            r, s = bits(pair)
            for orientation in (1, -1):
                u = tuple(orientation*multipliers*((j == r) + sign*(j == s)) for j in range(d-64))
                old = used.setdefault(a, set())
                # A nonzero quadratic x5*L(x0,...,x4) is excluded from DG
                # differences, also tested literally on the 1024 words.
                shift = len(old) // len(q)
                assert shift < 32
                w = 0
                for j in bits(shift):
                    w ^= mono(32 | (1 << j))
                book = {b ^ w for b in q}
                assert not book & old
                old.update(book)
                new.append(u)
    assert len(new) == len(set(new))
    M = 64 + 2*multipliers**2
    gate(16 + 2*multipliers**2, M, M)
    gate(36, 64, M)
    gate(16, 16, M)
    gate(14 + multipliers, 16, M)
    gate(14 + 2*multipliers - 2, 16, M)
    gate(2 + 2*multipliers, 4, M)
    assert 4*2*multipliers**2 <= M
    for u, v in combinations(new, 2):
        gate(32 + dot(u, v), M, M)
    for u in new:
        for x, t in profile:
            gate(36 + cost(x) + dot(u, t), M, norm(x, t))
    return count + len(new)*len(q)*len(aff)


def exhaustive(jobs):
    distances = {a ^ b: 16 for a in LABELS for b in LABELS}
    distances.update({a ^ b: 16 for a, b in combinations(AUX, 2)})
    assert not set(AUX) & set(LABELS)
    for a in AUX:
        for b in LABELS:
            distances.setdefault(a ^ b, 14)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'check'
        subprocess.run([*shlex.split(os.environ.get('CXX', 'c++')), '-O3', '-std=c++17',
                        '-march=native', str(HERE / 'check.cpp'), '-o', str(exe)], check=True)
        with tempfile.TemporaryFile(mode='w+') as f:
            print(len(distances), file=f)
            for x, target in distances.items():
                print(x, target, file=f)
            print(len(jobs), file=f)
            for x, y, limit, cap, expected in jobs:
                print(len(x), len(y), limit, cap, expected, file=f)
                print(*x, file=f)
                print(*y, file=f)
            f.seek(0)
            subprocess.run([str(exe)], stdin=f, check=True)


def verify():
    assert len(set(LABELS)) == len(LABELS) == 80
    assert len(SPACE) == 30 and len(basis(RM)) == 22
    dg = runpy.run_path(str(SIB / 'dim60-61-dg-spike-banks' / 'dg.py'))['code']()
    assert len(dg[0]) == 1024 and len(dg[1]) == 128
    assert len(basis(RM + dg[0] + dg[1])) == 22
    jobs, results = [], []
    def add(d, dense, extra, sparse, attached, poles):
        quadruples = planes(min(64, d))
        total = dense + extra + sparse + attached + quadruples + poles
        old = PREV[d-59]
        print(d, total, 'difference', total-old, flush=True)
        results.append(dict(dimension=d, comparison=old, dense=dense, extra=extra,
                            sparse=sparse, attached=attached, four=quadruples, pure=poles,
                            lower_bound=total, gain=total-old))

    for d in range(59, 64):
        dense, extra, poles = geometry(d, dg)
        _, _, sparse = load_banks('body'+str(d), d, jobs)
        add(d, dense, extra, sparse, 0, poles)

    dense = len(LABELS) << len(RM)
    _, sparse, _ = load_banks('body64', 64, jobs)
    add(64, dense, upper_geometry(64, dg, ()), sparse, 0, 0)
    base, sparse, _ = load_banks('body65', 65, jobs)
    assert all(not (x & evaluate(a)).bit_count() % 2 for x in base for a in AUX)
    single = {u: load_banks('pairs'+str(u), 65, jobs, True) for u in TAGS}
    double = {(u, i): load_banks('split'+str(u)+str(i), 65, jobs, True)
              for u in TAGS for i in range(2)}
    for stock in ([(u, single[u]) for u in TAGS],
                  [(u, double[u, i]) for u in TAGS for i in range(2)]):
        for u, (x, _, _) in stock:
            for a in AUX:
                assert all(not (evaluate(a) & (v ^ evaluate(u))).bit_count() % 2 for v in x)
            jobs.append((base, x, 8, 8, 0))
        for (u, (x, _, _)), (v, (y, _, _)) in combinations(stock, 2):
            cap = 8 if u == v else 7
            jobs.append((x, y, cap, cap, 0))

    tags = [(3, 5073), (5, 2422), (6, 6823)]
    both = tags + [(9, 6823), (10, 2422), (12, 5073)]
    for d, pairs in [(65, []), (66, []), (67, tags), (68, both)]:
        extra = upper_geometry(d, dg, pairs)
        if d == 65:
            attached = single[5073][2]
        elif d == 66:
            attached = sum(entry[2] for entry in single.values())
        elif d == 67:
            attached = sum(entry[1] for entry in single.values())
        else:
            attached = sum(entry[1] for entry in double.values())
        assert all((a & b).bit_count() == (u != v)
                   for (a, u), (b, v) in combinations(pairs, 2))
        add(d, dense, extra, sparse, attached, {65: 2, 66: 6, 67: 12, 68: 24}[d])
    exhaustive(jobs)
    return results


if __name__ == '__main__':
    data = verify()
    assert all(r['gain'] > 0 for r in data)
    assert data == json.loads((HERE / 'claims.json').read_text())
    print('All checks passed for 59–68D.')
