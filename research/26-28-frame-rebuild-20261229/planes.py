"""Replay the classification in each plane used in the extended examples."""
import numpy as np
from itertools import combinations
from assemble import extra_parts, geometry, B, Q, ids, domain, require, HERE, extension
from rigidity import full_test, reduce_sites, search


def replay(d, W):
    planes = extra_parts(d)
    extras = []
    checked = {}
    seen = []
    for f, lines, t in planes:
        a = np.unique(f)
        found = []
        for h in ids[1:]:
            if (B[h, a] == 0).all():
                for k in ids[1:]:
                    if k < (k ^ h) and (B[k, a] == 1).sum() == 32:
                        candidate = domain(h, k)
                        if (len(candidate) == 32 and np.isin(candidate, f).all()
                            and np.isin(np.setdiff1d(f, candidate), [k, h ^ k]).all()
                            and (B[h, k] == 0) and Q[h] == Q[k] == 0):
                            found.append((int(h), int(k)))
        require(len(found) == 1, "Distinguished pair")
        h, k = found[0]
        tags = domain(h, k)
        if (h, k) not in checked:
            names, graph = reduce_sites(tags, W)
            codes = search(names, graph)
            full_test(tags, codes, h, k)
            checked[h, k] = codes
        v = lines[:, np.searchsorted(f, tags)].min(0)
        require((checked[h, k] == v).all(1).any(), "Core assignment")
        extras.extend([k, h ^ k])
        seen.append((h, t))
    require(len(set(extras)) == (2 if d == 26 else 3), "Number of extra frames")
    if d == 28:
        for (h, s), (k, t) in combinations(seen, 2):
            require(((s @ t.T == 0).all() if h == k else (abs(s @ t.T) == 16).all()),
                    "Relative planes")
    x = extension(d)
    require(np.array_equal(x, np.load(HERE / f'core{d}.npz')['fixed']), "Core file")
    print("Sharp core", d, "square count", sum(len(f) * 32 for f, v, t in planes),
          "rows", len(x), flush=True)


if __name__ == '__main__':
    W = geometry()[2]
    for d in [26, 27, 28]:
        replay(d, W)
