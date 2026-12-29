"""Sharp dense-code bound within the rank-30 span, including nonlinear subsets."""
from itertools import combinations
from operator import xor
from functools import reduce

from verify import LABELS, SPACE, basis

BAD = (0x3c00660000005a00, 0x45084002012a0420, 0x30180082280042c0,
       0x4200068809221800, 0x0b102008200804e0)


def limit():
    assert len(SPACE) == len(basis(SPACE + list(BAD))) == 30
    assert all(w.bit_count() == 12 for w in BAD)
    assert len(basis(BAD)) == 4 and reduce(xor, BAD) == 0
    block = [0]
    for w in BAD[:4]:
        block += [w ^ y for y in block]
    assert len(set(block)) == 16
    # Translate one member to zero. A six-set would give five more
    # vertices, pairwise and individually avoiding all five differences.
    candidates = [v for v in block if v and v not in BAD]
    def allowed(t):
        return all((a ^ b) not in BAD for a, b in combinations(t, 2))
    assert not any(allowed(t) for t in combinations(candidates, 5))
    assert any(allowed(t) for t in combinations(candidates, 4))
    cap = 5 * (1 << (30 - 4))
    assert cap == len(LABELS) * 2**22 == 335544320
    return cap


if __name__ == '__main__':
    print('Upper bound within the specified binary span:', limit())
