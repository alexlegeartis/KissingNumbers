"""Optional exhaustive check for unions of orbits under the specified group."""
from itertools import combinations
from math import comb

from verify import permutations, require, supports40


def subsets(size):
    for positions in combinations(range(20), size):
        yield sum(1 << i for i in positions)


def move(mask, p):
    result = 0
    while mask:
        bit = mask & -mask
        result |= 1 << p[bit.bit_length()-1]
        mask ^= bit
    return result


def admissible(a, b, weight_b, tests):
    for u, p, overlap in tests:
        if overlap + weight_b <= 4:
            # Tests are sorted by decreasing first-line overlap.
            return True
        v = move(b, p)
        if (u != a or v != b) and overlap + (b & v).bit_count() > 4:
            return False
    return True


def sparse_orbits(group):
    # First fix an orbit representative on the first line. Then quotient
    # the choices on the second line by the stabilizer of the first subset.
    covered = 0
    for size in range(9):
        used = set()
        for a in subsets(size):
            if a in used:
                continue
            images = [move(a, p) for p in group]
            orbit = set(images)
            used.update(orbit)
            stabilizer = [p for p, h in zip(group, images) if h == a]
            # Try permutations with large overlap on the first line first.
            tests = sorted(((u, p, (a & u).bit_count()) for u, p in zip(images, group)),
                           key=lambda x: -x[2])
            seen = set()
            for b in subsets(8-size):
                if b in seen:
                    continue
                choices = {move(b, p) for p in stabilizer}
                seen.update(choices)
                count = len(orbit)*len(choices)
                covered += count
                if admissible(a, b, 8-size, tests):
                    members = {u | (move(b, p) << 20) for u, p in zip(images, group)}
                    require(len(members) == count, 'orbit size')
                    yield members
    require(covered == comb(40, 8), 'coverage of all octads')


def maximum(orbits):
    # Invariance lets us fix one member when comparing two orbits.
    compatible = []
    for i, family in enumerate(orbits):
        h = next(iter(family))
        compatible.append({j for j in range(i)
                           if all((h & t).bit_count() <= 4 for t in orbits[j])})

    def best(indices):
        return max((len(orbits[i]) + best(indices & compatible[i]) for i in indices),
                   default=0)

    return best(set(range(len(orbits))))


def main():
    orbits = list(sparse_orbits(permutations()))
    require(len(orbits) == 41, 'admissible orbits')
    score = maximum(orbits)
    require(score == len(supports40()), 'maximum under the group')
    print(f'PASS  {len(orbits)} admissible orbits, maximum {score:,} octads under this group')


if __name__ == '__main__':
    main()
