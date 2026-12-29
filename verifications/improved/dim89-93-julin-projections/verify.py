"""Larger ten- and eleven-row signed codes for dimensions 89 and 91–93."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = 'dim88-95-golay-shortening/'
PARENT = 'dim89-96-heads-and-rows/'
wt = int.bit_count

# Translation before permutation, then the source slot of each output bit.
CHARTS = (
    (80, (10, 1, 8, 3, 4, 6, 9, 0, 5, 2, 7)),
    (576, (8, 10, 3, 4, 6, 5, 2, 0, 7, 1, 9)),
    (16, (2, 0, 3, 8, 4, 6, 10, 1, 5, 7, 9)),
    (12, (4, 2, 6, 3, 1, 0, 10, 7, 9, 5, 8)),
)


def inputs():
    data = {}
    for line in (HERE/'inputs.sha256').read_text().splitlines():
        digest, name = line.split()
        raw = (HERE.parent/name).read_bytes()
        assert sha256(raw).hexdigest() == digest, name
        data[name] = json.loads(raw) if name.endswith('.json') else raw
    return data


def span(rows):
    words = [0]
    for v in rows:
        words += [x ^ v for x in words]
    assert len(set(words)) == len(words)
    return words


def signs():
    seeds = ('001122', '002211', '010212', '020121', '012021', '011332',
             '012313', '013123', '013231', '021133', '311111', '200000', '022222')
    gray = (0, 1, 3, 2)
    return {sum(gray[(a*int(s[(i+k) % 6])) % 4] << (2*i) for i in range(6)) >> 1
            for s in seeds for k in range(6) for a in (1, 3)}


def label(i):
    return wt(i & 69) % 2 + 2*(wt(i & 10) % 2)


def support(w):
    return sum(bool(w >> (2*i) & 3) << i for i in range(11))


def inner(charts):
    dodeca = span(sum(int(x) << (2*((i+j) % 12)) for i, x in enumerate('210100100101'))
                  for j in range(12))
    axes = [w for w in dodeca if w < 1 << 22]
    assert len(axes) == 1024 and min(wt(support(w)) for w in axes[1:]) == 6
    short = [w & ((1 << 20)-1) for w in axes]
    assert len(set(short)) == 1024 and min(wt(support(w)) for w in short[1:]) == 5
    old10 = [w for w in axes if w < 1 << 20]
    assert len(old10) == 256 and set(old10) < set(short)
    S = signs()
    small = {s for s in S if s < 1024}
    assert (len(S), len(small)) == (144, 72)
    assert min(wt(a ^ b) for a, b in combinations(S, 2)) == 3
    assert len(charts) == 4
    banks = []
    for shift, perm in charts:
        assert sorted(perm) == list(range(11)) and 0 <= shift < 2048
        bank = {sum((((s ^ shift) >> j) & 1) << i for i, j in enumerate(perm)) for s in S}
        assert len(bank) == 144 and min(wt(a ^ b) for a, b in combinations(bank, 2)) >= 3
        banks.append(bank)
    extra = [a ^ 117 for i, a in enumerate(axes) if label(i) == 0]
    assert len(extra) == 256 and not set(axes) & set(extra)
    # Within either bank the axis distances are inherited from the linear code.
    # Across banks check the actual words, without any linear indexing assumption.
    shared = Counter()
    for i, a in enumerate(axes):
        for b in extra:
            equal = 2047 ^ support(a ^ b)
            if wt(equal) >= 6:
                shared[label(i), equal] += 1
    counts = Counter()
    for (_, m), n in shared.items():
        counts[wt(m)] += n
    assert counts == {6: 20*256, 7: 10*256}
    for group, m in shared:
        # The new signs are all positive or all negative.
        assert all((s & m) not in (0, m) for s in banks[group])
        assert 8*(wt(m)-2) <= 44
    assert 8*(11-2*3) <= 44 and 8*(10-2*3) <= 40
    return (len(short)-len(old10))*len(small), len(extra)*2


def patterns(data):
    g = (7, 1, 4, 4, 2, 7, 3, 3, 4, 7, 2, 1)
    words = span((1 << 23) + sum((a & 1) << (i+j) for j, a in enumerate(g)) for i in range(12))
    p = data[OLD+'patterns.json'][0]
    assert (p['mask'], p['pivot']) == (3, 3)
    eleven = [(words[u % 4096] & ~8, words[u // 4096] & ~8) for u in p['ids']]
    eleven.extend(map(tuple, data['dim88-89-golay-variable-punctures/patterns_extra.json']))
    ten = list(map(tuple, data[OLD+'weight10.json']))
    for modes, rows, n in ((ten, 10, 11), (eleven, 11, 982)):
        assert len(modes) == len(set(modes)) == n
        assert all(wt(a | b) == rows and (a | b) & 3 == 0 for a, b in modes)
    return ten, eleven


def short_rows(data):
    for line in data['dim89-mixed-matching-rows/witness.txt'].splitlines():
        m, tags = map(int, line.split())
        a = b = 0
        for i in range(24):
            if (m >> i) & 1:
                tag = 1 + tags % 3
                a |= (tag & 1) << i
                b |= (tag >> 1) << i
                tags //= 3
        assert not tags and a | b == m and wt(m) in (5, 6, 7, 8)
        yield a, b


def check_pair(x, y):
    a, b = x
    c, d = y
    common = (a | b) & (c | d)
    raw = wt(common) + wt(common & ~((a ^ c) | (b ^ d)))
    assert raw**2 <= wt(a | b)*wt(c | d)


def interfaces(data, modes):
    for a, b in combinations(modes, 2):
        check_pair(a, b)
    short = list(short_rows(data))
    assert len(short) == 925
    stock = data['dim91-93-flat-parity-extensions/flat_supports.json']
    select = data['dim91-93-triality-matching-transfer/selection.json']
    flats = [m << 2 for key in ('six', 'seven') for m, tag in stock[key] for _ in range(2)]
    kept = [flats[i] for i in select['keep_old']]
    assert len(kept) == 16 and all(wt(m) == 7 for m in kept)
    for mode in modes:
        for x in short:
            check_pair(mode, x)
        m = mode[0] | mode[1]
        w = wt(m)
        assert all(2*wt(m & z)**2 <= 7*w for z in kept)
        assert 4*(4*w)**2 <= (8*w)*88       # dense
        assert 4*16**2 <= (8*w)*16         # four unit rows or triple with head
        assert 4*20**2 <= (8*w)*36         # anisotropic 1,2,2
        assert 4*4**2 <= (8*w)*2           # single D4 root


def replay():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    data = inputs()
    add10, add11 = inner(CHARTS)
    ten, eleven = patterns(data)
    interfaces(data, ten+eleven)
    assert len(ten)*256*72 + len(eleven)*1024*144 == 145004544
    a, b = len(ten)*add10, len(eleven)*add11
    return [dict(dimension=r['dimension'], comparison=r['lower_bound'],
                 ten=a, eleven=b, gain=a+b, lower_bound=r['lower_bound']+a+b)
            for r in data[PARENT+'claims.json'] if r['dimension'] in (89, 91, 92, 93)]


if __name__ == '__main__':
    rows = replay()
    assert [r['dimension'] for r in rows] == [89, 91, 92, 93]
    assert rows == json.loads((HERE/'claims.json').read_text())
    for r in rows:
        print(r['dimension'], r['lower_bound'], 'gain', r['gain'])
    print('All checks passed for 89D and 91–93D.')
