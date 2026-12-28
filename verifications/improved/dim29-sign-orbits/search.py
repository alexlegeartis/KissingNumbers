"""Recreate the finite search spaces and optionally optimize the remaining section."""
import argparse
from itertools import combinations, product

from verify import FLIPS, HERE, LOCAL, TAIL, expand, norm, np, require


def alphabet():
    eye = np.eye(8, dtype=np.int16)
    roots = [4*(s*a + t*b) for a, b in combinations(eye, 2)
             for s, t in product((1, -1), repeat=2)]
    roots.extend(2*np.array(x) for x in product((1, -1), repeat=8) if sum(x) % 4 == 0)
    roots = np.array(roots, dtype=np.int16)
    gram = roots @ roots.T

    def sums(value):
        i, j = np.nonzero(np.triu(gram == value, 1))
        return np.unique(roots[i] + roots[j], axis=0)

    heavy, long = sums(0), sums(16)
    require((len(roots), len(heavy), len(long)) == (240, 2160, 6720), 'E8 alphabet')
    return roots, heavy, long


def representatives(x):
    return x[x[np.arange(len(x)), np.argmax(abs(x), axis=1)] > 0]


def products(heads, tails, fixed):
    # For every distinct exterior tail, take the strongest bound from all its heads.
    heads = representatives(heads)
    valid = np.ones((len(heads), len(tails)), dtype=bool)
    t, which = np.unique(fixed[:, 8:], axis=0, return_inverse=True)
    for i, p in enumerate(t):
        h = fixed[which.ravel() == i, :8]
        highest = (heads.astype(np.float32) @ h.astype(np.float32).T).max(axis=1)
        valid &= highest[:, None] + (tails @ p)[None, :] <= 64
    i, j = np.nonzero(valid)
    return np.column_stack((heads[i], tails[j]))


def seeds(heavy, outside):
    signs = np.array(list(product((-4, 4), repeat=4)), dtype=np.int16)
    tails = np.vstack([np.insert(signs, j, 0, axis=1) for j in range(5)])
    possible = products(heavy, tails, outside)
    lookup = set(map(bytes, possible))
    result = []
    for row in possible:
        orbit = np.tile(row, (4, 1))
        orbit[:, 8:] *= FLIPS
        if tuple(row) == min(map(tuple, orbit)) and set(map(bytes, orbit)) <= lookup:
            result.append(row)
    return np.array(result)


def optimize(tips):
    from ortools.sat.python import cp_model
    model = cp_model.CpModel()
    take = [model.new_bool_var('') for _ in tips]
    edges = np.triu(abs(tips @ tips.T) > 64, 1)
    for i, j in zip(*np.nonzero(edges)):
        model.add_at_most_one(take[i], take[j])
    model.maximize(sum(take))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    status = solver.solve(model)
    require(status == cp_model.OPTIMAL, 'Unfinished optimization')
    print(f'Fixed seeds, solver optimum {int(solver.objective_value)} antipodal pairs')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--optimize', action='store_true', help='Requires OR-Tools')
    args = parser.parse_args()
    roots, heavy, long = alphabet()
    with np.load(HERE/'section.npz', allow_pickle=False) as data:
        original, _ = expand(data)
        chosen = data['seeds'].astype(np.int16)
        stored = data['tips'].astype(np.int16)
    active = (norm(original[:, TAIL]) == 128) | np.any(
        np.delete(original, LOCAL, axis=1) != 0, axis=1)
    fixed = np.unique(original[active][:, LOCAL], axis=0).astype(np.int16)
    allowed = seeds(heavy, fixed)
    print(f'{len(allowed)} orbits of eight points')
    # The seeds in the certificate need not use the same head sign convention.
    lookup = set(map(bytes, allowed))
    for row in chosen:
        orbit = np.tile(row, (4, 1))
        orbit[:, 8:] *= FLIPS
        require(bool(lookup.intersection(map(bytes, np.vstack((orbit, -orbit))))), 'Seed')
    rows = np.repeat(chosen, 4, axis=0)
    rows[:, 8:] *= np.tile(FLIPS, (len(chosen), 1))
    fixed = np.vstack((fixed, rows, -rows))
    eye = np.eye(5, dtype=np.int16)
    d5 = np.array([4*(s*a + t*b) for a, b in combinations(eye, 2)
                   for s, t in product((1, -1), repeat=2)])
    tips = np.vstack((products(2*roots, np.zeros((1, 5), np.int16), fixed),
                      products(heavy, np.vstack((8*eye, -8*eye)), fixed),
                      products(long, d5, fixed)))
    print(f'{len(tips)} remaining candidate pairs, {len(stored)} chosen')
    require(len(tips) == 596 and set(map(bytes, stored)) <=
            set(map(bytes, np.vstack((tips, -tips)))), 'Candidate pairs')
    if args.optimize:
        optimize(tips)


if __name__ == '__main__':
    main()
