"""Generate input for check_extension.cpp using the 38D projection."""
import json
from pathlib import Path
from runpy import run_path

P = Path(__file__).resolve().parent
proof = run_path(str(P / 'verify.py'))
original = proof['original']
require = original['require']
require(proof['verify']()['lower_bound'] == 711036, 'input construction')
data = json.loads((proof['prior']['PARENT'] / 'dense.json').read_text())
line = proof['LINE']
order = line + tuple(sorted(set(range(38)) - set(line)))
octads = original['supports'](38, original['supports40']())
perms = [p[:19] for p in original['permutations']() if p[19] == 19]


def permute(octad, p):
    return tuple(sorted(19*(j//19) + p[j % 19] for j in octad))


for p in perms:
    require({permute(octad, p) for octad in octads} == octads, 'sparse permutation')
print(len(octads), len(perms))
for octad in octads:
    print(sum(1 << j for j in octad))
for p in perms:
    print(*p)
print(*order)
print(*proof['sign_code']())

# Label vertices of the square in binary order (++,-+,+-,--).
offsets = [next(x for x, u, v in proof['SQUARE']
                if (u, v) == (1 - 2*(label & 1), 1 - 2*(label >> 1)))
           for label in range(4)]
require(offsets[0] == 0 and offsets[1] ^ offsets[2] == offsets[3], 'square translations')


def quotient(extra):
    """Syndrome of each body axis modulo the generators and any free offsets."""
    basis = {}
    for z in data['generators'] + extra:
        while z:
            p = z.bit_length() - 1
            if p not in basis:
                basis[p] = z
                break
            z ^= basis[p]
    free = sorted(set(range(36)) - set(basis))

    def syndrome(v):
        for p in sorted(basis, reverse=True):
            if (v >> p) & 1:
                v ^= basis[p]
        return sum(((v >> p) & 1) << i for i, p in enumerate(free))

    return len(free), [syndrome(1 << i) for i in range(36)], list(map(syndrome, offsets))


require(1414213**2 < 2*10**12 < 1414214**2, "sqrt(2) bounds")


def distance(n, active, label):
    """Smallest d with n-h-2d+(h-2j)*sqrt(2) <= sqrt(10n), h active heads."""
    h = active.bit_count()
    k = h - 2*(label & active).bit_count()

    def cutoff(s):
        for d in range(37):
            x = 1_000_000*(n - h - 2*d) + s*k
            if x <= 0 or x*x <= 10*n*10**12:
                return d
        raise ValueError('distance')
    a = cutoff(1414213)
    require(a == cutoff(1414214), 'sqrt(2) enclosure')
    return a


for active in range(4):
    free_offsets = [offsets[bit] for bit in (1, 2) if not active & bit]
    rank, columns, translations = quotient(free_offsets)
    print(rank, *columns, *translations)
    for n in range(25, 37 + active.bit_count()):
        print(*(distance(n, active, j) for j in range(4)))
