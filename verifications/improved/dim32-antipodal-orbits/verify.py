"""Reconstruct the antipodal 32D configuration. Uses only Python 3.10+."""
from collections import Counter
from itertools import combinations
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
ALL = (1 << 32) - 1


def require(condition, label):
    if not condition:
        raise ValueError(label)


def dense(generators):
    require(len(generators) == 17, 'dense generator count')
    code = [0]
    for g in generators:
        require(type(g) is int and 0 < g <= ALL, 'generator')
        code += [w ^ g for w in code]
    # The weight condition also rules out a nonempty vanishing combination.
    require(min(w.bit_count() for w in code[1:]) >= 8, 'dense distance')
    require(ALL in code, 'dense antipodes')
    return len(code)


def axes(h):
    require(type(h) is int and 0 < h <= ALL and h.bit_count() == 8, 'octad support')
    return [i for i in range(32) if h >> i & 1]


def expand(data, order, count):
    identity = tuple(range(32))
    group, seen = [identity], {identity}
    for p in data['permutations']:
        require(sorted(p) == list(identity), 'permutation')
    for p in group:
        for q in data['permutations']:
            r = tuple(p[i] for i in q)
            if r not in seen:
                require(len(group) < order, 'group order exceeded')
                group.append(r)
                seen.add(r)
    require(len(group) == order, 'group order')
    result = set()
    for h in data['seeds']:
        positions = axes(h)
        orbit = {sum(1 << p[i] for i in positions) for p in group}
        require(result.isdisjoint(orbit), 'repeated orbit')
        result.update(orbit)
    require(len(result) == count, 'layer size')
    return result


def signed(row):
    h, *checks = row
    axes(h)
    require(len(checks) in (2, 4), 'number of parity checks')
    for p, b in checks:
        require(type(p) is int and p > 0 and not p & ~h and b in (0, 1), 'parity equation')
    keep = set()
    s = h
    while True:
        flags = [(s & p).bit_count() % 2 == b for p, b in checks]
        if all(flags[:2]) and (len(flags) == 2 or not all(flags[2:])):
            keep.add(s)
        if not s:
            break
        s = (s - 1) & h
    require(len(keep) == (64 if len(checks) == 2 else 48), 'sign family size')
    require(all((h ^ s) in keep for s in keep), 'missing antipode')
    return keep


def verify(data):
    n = dense(data['dense'])
    base = expand(data['base'], 1008, 1036)
    rest = expand(data['completion'], 6, 669)
    require(base.isdisjoint(rest), 'repeated full support')
    full = base | rest
    # A full support has all 128 even signings. A single sign change
    # is impossible and negating all eight signs preserves the parity.
    occupied = set()
    for h in full:
        for five in combinations(axes(h), 5):
            require(five not in occupied, 'full vs full')
            occupied.add(five)
    points, sizes, used = [], Counter(), set()
    for row in data['signed']:
        h = row[0]
        require(h not in used, 'repeated partial support')
        used.add(h)
        require(occupied.isdisjoint(combinations(axes(h), 5)), 'full vs partial')
        signs = signed(row)
        sizes[len(signs)] += 1
        points.extend((h, s) for s in signs)
    require(sizes == {64: 24, 48: 4}, 'partial support counts')
    # This includes pairs on the same support. Each mismatched sign
    # decreases the ordinary product by eight in the norm-32 scale.
    for (a, s), (b, t) in combinations(points, 2):
        common = a & b
        dot = 4*common.bit_count() - 8*(common & (s ^ t)).bit_count()
        require(dot <= 16, 'partial vs partial')
    # Roots have two entries of magnitude four. Any other distinct
    # root agrees on at most one axis. Octads have magnitude two.
    # A dense sign vector against any octad gives at most 8*2.
    edges = 32*31//2
    total = n + 128*len(full) + len(points) + 4*edges
    return dict(dimension=32, dense=n, full_supports=len(full), partial_points=len(points),
                star_banks=0, root_edges=edges, lower_bound=total, comparison=352992,
                gain=total-352992, published=353024, antipodal_pairs=total//2)


def main():
    result = verify(json.loads((HERE / 'd32.json').read_text()))
    require([result] == json.loads((HERE / 'claims.json').read_text()), 'population ledger')
    require(result['lower_bound'] == result['published'], 'dated comparison')
    print(f"PASS 32D  {result['lower_bound']:,} points in {result['antipodal_pairs']:,} pairs")


if __name__ == '__main__':
    main()
