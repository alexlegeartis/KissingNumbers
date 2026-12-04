#!/usr/bin/env python3
"""Integer replay of the marked-hotspot parity obstruction on the 415364 stock."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = ROOT / 'verifications' / 'improved'
DIGESTS = {
    'verifications/improved/dim35-shared-root-heads/code_data.json':
        '0f44ca2ff564941d58f92cbb0c47ada139612196fd3d69a547d5318f78009d05',
    'verifications/improved/dim35-octad-switches/witness.json':
        '3e8a212b8a8ee4c6d81a45134dae67b99fbfbc4a4f990fc174c42af987e01e16',
    'research/dim35-noncongruent-415364-20261130/witness.json': '598b626b984b9d58f7bbe4f98c69ea2be9599f81293b10ab032eb351f7075b84',
}


def load(name):
    raw = (ROOT / name).read_bytes()
    assert sha256(raw).hexdigest() == DIGESTS[name]
    return json.loads(raw)


def mask(indices):
    return sum(1 << i for i in indices)


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            i = row.bit_length() - 1
            if i not in basis:
                basis[i] = row
                break
            row ^= basis[i]
    return len(basis)


def verify():
    src = load('verifications/improved/dim35-shared-root-heads/code_data.json')
    stock = [int(x) for x, _ in src['full_parity_supports']]
    edits = load('verifications/improved/dim35-octad-switches/witness.json')
    for i, old, new in edits['octads']:
        assert stock[i] == mask(old)
        stock[i] = mask(new)
    edits = load('research/dim35-noncongruent-415364-20261130/witness.json')
    for (i, old), new in zip(edits['old_remove'], edits['new_supports'], strict=True):
        assert stock[i] == mask(old)
        stock[i] = mask(new)
    assert len(stock) == len(set(stock)) == 2202
    assert all(0 < x < 1 << 35 and x.bit_count() == 8 for x in stock)
    assert all((u & v).bit_count() <= 4 for u, v in combinations(stock, 2))

    # Raw overlap bound is sqrt(2 N), N = 31 + a^2 + sum_j b_j^2.
    # Scale the amplitudes by 100. Their independent intervals are
    # a in [248,252] and each b_j in [187,188] at this scale.
    nmax = 31*100**2 + 252**2 + 3*188**2
    gate2 = 2 * nmax
    assert (400+248+3*187-200)**2 > gate2  # 3 marks + hot, even after parity correction
    assert (600+248+187)**2 > gate2        # 1 mark + hot, requires a parity correction
    assert (500+248+2*187)**2 > gate2      # 2 marks + hot, requires a parity correction
    assert 2*(31*100**2 + 248**2 - 3*188**2) > nmax  # same hot, any tail signs
    assert 2*(30*100**2 - 2*252*100 + 3*187**2) > nmax  # different hots, matching tail signs
    assert 2*(30*100**2 - 2*252*100 + 2*187**2 - 188**2) > nmax  # one spare sign differs
    assert (31*100-252)**2 > 8*nmax  # a daughter conflicts with its unmodified parent

    ranks = Counter()
    fewest_odd = [2202, 2202, 2202]
    for i, j in combinations(range(35), 2):
        hotpair = (1 << i) | (1 << j)
        rows = [w ^ hotpair for w in stock if w & hotpair == hotpair]
        assert all(w.bit_count() == 6 and not w & hotpair for w in rows)
        ranks[rank(rows)] += 1
        rem = [k for k in range(35) if k not in (i, j)]
        hits = Counter()
        for w in rows:
            sites = [1 << k for k in rem if w >> k & 1]
            for size in (1, 2, 3):
                hits.update(map(sum, combinations(sites, size)))
        for x, y, z in combinations((1 << k for k in rem), 3):
            a, b, c = hits[x], hits[y], hits[z]
            ab, ac, bc = hits[x | y], hits[x | z], hits[y | z]
            fewest_odd[0] = min(fewest_odd[0], a, b, c)
            fewest_odd[1] = min(fewest_odd[1], a+b-2*ab, a+c-2*ac, b+c-2*bc)
            odd3 = a+b+c-2*(ab+ac+bc)+4*hits[x | y | z]
            fewest_odd[2] = min(fewest_odd[2], odd3)
    # The span on the 33 remaining labels is exactly the even-weight
    # subspace. Its only nonzero annihilator is the full 33-set.
    assert ranks == {32: 595}
    assert fewest_odd == [3, 5, 4]
    return dict(spare_triples_covered=6545, hot_pair_rank_histogram=dict(ranks),
                min_odd_supports_by_spare_difference_weight=fewest_odd,
                max_daughters_per_parent_with_full_octads=1, octad_supports=len(stock))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    print(json.dumps(verify(), sort_keys=True))
