"""Price one-coordinate extensions of the 40D projective octad supports."""
from collections import Counter, defaultdict
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
from math import comb
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[2] / 'verifications' / 'improved'
spec = spec_from_file_location('lines', SOURCE/'dim38-40-two-projective-lines'/'verify.py')
lines = module_from_spec(spec)
spec.loader.exec_module(lines)


def extensions(octads):
    owner = {five: block for block in octads for five in combinations(block, 5)}
    assert len(owner) == 5415*56
    group = lines.permutations()
    assert len({tuple(sorted(p[:3])) for p in group}) == comb(20, 3)
    # Every seven-set has at least three axes on one line. The action
    # is transitive on unordered triples there and preserves the octads.
    found = {}
    for start in (0, 20):
        triple = set(range(start, start+3))
        for rest in combinations(sorted(set(range(40))-triple), 4):
            candidate = tuple(sorted(triple.union(rest)))
            if candidate in found:
                continue
            blocker = None
            for five in combinations(candidate, 5):
                block = owner.get(five)
                if block is None:
                    continue
                if blocker is not None and blocker != block:
                    break
                blocker = block
            else:
                assert blocker is not None
                for p in group:
                    move = p + tuple(i+20 for i in p)
                    seven = tuple(sorted(move[i] for i in candidate))
                    parent = tuple(sorted(move[i] for i in blocker))
                    assert found.setdefault(seven, parent) == parent
    return found


def main():
    octads = lines.supports40()
    lines.check_sparse(40, octads)
    found = extensions(octads)
    overlaps = Counter(len(set(b).intersection(s)) for s, b in found.items())
    assert overlaps == {7: 43320, 5: 20520}
    outside = [s for s, b in found.items() if not set(s).issubset(b)]
    counts = Counter(f for s in outside for f in combinations(s, 4))
    frequent = {f for f, n in counts.items() if n == 58}
    assert len(frequent) == 3420
    use = Counter(sum(f in frequent for f in combinations(s, 4)) for s in outside)
    assert use == {7: 6840, 9: 6840, 13: 6840}
    limit = len(frequent)//min(use)
    assert limit == 488

    # In one additional coordinate at most three such seven-sets can
    # share the same deleted octad. Test all four-cliques directly.
    donors = defaultdict(list)
    for s in outside:
        donors[found[s]].append(set(s))
    assert Counter(map(len, donors.values())) == {4: 1710, 12: 1140}
    for group in donors.values():
        for four in combinations(group, 4):
            assert any(len(s & t) >= 4 for s, t in combinations(four, 2))

    for k in (1, 2, 3):
        d = 40+k
        gain = 2*limit//3 if k == 1 else k*limit
        gain += comb(k, 2)*(comb(40, 3)//comb(6, 3)) + comb(k, 3)*(comb(40, 2)//comb(5, 2))
        points = 655360 + 4096 + 2*d*(d-1) + 128*(len(octads)+gain)
        print(f'{d}D at most {gain} additional octads and {points:,} points')
        assert points < {41: 1460076, 42: 1991475, 43: 2921672}[d]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
