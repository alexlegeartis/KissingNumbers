from assemble import *
from itertools import combinations


def families(groups):
    ok = {(i, j): compatible(groups[i], groups[j]) for i, j in combinations(range(len(groups)), 2)}

    def find(pre):
        j = len(pre)
        if j == len(groups):
            yield pre
            return
        take = np.ones(64, dtype=bool)
        for i, v in enumerate(pre):
            take &= ok[i, j][v]
        for x in np.flatnonzero(take):
            yield from find(pre + [int(x)])
    return np.array(list(find([])))


def farthest(groups, prior):
    options = families(groups)
    count = np.zeros(len(options), dtype=int)
    stay = np.zeros(len(options), dtype=int)
    for i, (f, y, t) in enumerate(groups):
        # Original signed lifts coincide exactly when the corresponding line label agrees.
        overlap = (y == y[prior[i]]).sum((1, 2))
        count += 128 * overlap[options[:, i]]
    # Count retained equatorial endpoints in common by their first-block axes.
    _, U, _, V = geometry()
    for z in set(tuple(f) for f, y, t in groups):
        old = np.zeros((32, 8), bool)
        new = np.zeros((len(options), 32, 8), bool)
        for i, (f, y, t) in enumerate(groups):
            if tuple(f) != z:
                continue
            occ = abs((V[y[:, 0, :, None]] * U[f]).sum(3)) == 32
            old |= occ[prior[i]]
            new |= occ[options[:, i]]
        stay += 64 * (old & new).sum((1, 2))
    index = np.lexsort((stay, count))[0]
    print("Choices", len(options), "lifting overlap", count[index], "deleted overlap", stay[index])
    return options[index]


def build_files():
    for d in [26, 27, 28]:
        _, groups, prior, moving = layers(d)
        sel = farthest(groups, prior)
        print(d, "before", prior, "after", sel)
        x, r = make(d, sel)
        y, _ = make(d, prior)
        lost = ~np.isin(key(y), key(x))
        print("Fixed rows changed", lost.sum())
        np.savez_compressed(HERE / f"code{d}.npz", fixed=x, rays=r, choice=sel)
        w = extension(d)
        print("Extended core", w.shape)
        np.savez_compressed(HERE / f"core{d}.npz", fixed=w.astype(np.int8),
                            rays=np.empty((0, d), dtype=np.int32))


if __name__ == '__main__':
    build_files()
