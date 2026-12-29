"""Verify the finite steps of the proof for arbitrary planar rotations."""
from functools import lru_cache
import numpy as np
from geometry import B, Q, ids, roots, singular, geometry, domain, require


def adjacency_bits(a):
    rows = np.packbits(a, axis=1, bitorder='little')
    return [int.from_bytes(row.tobytes(), 'little') for row in rows]


def span(word):
    s = {0}
    for x in word:
        s |= {int(x) ^ y for y in s}
    return list(s)


def reduce_sites(tags, W):
    w = W[tags].reshape(-1, 16)
    n = len(w)
    graph = w @ w.T == 32
    nbr = adjacency_bits(graph)
    parent = list(range(n))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def witness(pool, size):
        if not size:
            return []
        while pool.bit_count() >= size:
            bit = pool & -pool
            pool ^= bit
            i = bit.bit_length() - 1
            rest = witness(pool & nbr[i], size - 1)
            if rest is not None:
                return [i] + rest
        return None

    for u in range(n):
        for v in range(32 * (u // 32), u):
            if root(u) == root(v):
                continue
            seven = witness(nbr[u] & nbr[v], 7)
            if seven is None:
                continue
            chosen = np.array([u] + seven)
            require(graph[np.ix_(chosen, chosen)].sum() == 56 and graph[v, seven].all(),
                    "Seven common neighbours")
            frames = tags[chosen // 32]
            flat = span(frames)
            require(len(set(frames)) == 8 and len(flat) == 16 and (Q[flat] == 0).all(),
                    "Totally singular 4-space")
            require(len(span(frames ^ frames[0])) == 8, "Affine hyperplane")
            parent[root(u)] = root(v)
    parts = {}
    for i in range(n):
        parts.setdefault(root(i), []).append(i)
    blocks = np.array(list(parts.values()))
    require(blocks.shape == (128, 8), "Component sizes")
    g = graph[blocks[:, :, None, None], blocks[None, None, :, :]].any((1, 3))
    # Only use edges with a verified eight-clique. Other edges can be omitted.
    edges = np.zeros_like(g)
    for i, j in zip(*np.where(np.triu(g, 1))):
        for l, r in zip(*np.where(graph[np.ix_(blocks[i], blocks[j])])):
            u, v = blocks[i, l], blocks[j, r]
            six = witness(nbr[u] & nbr[v], 6)
            if six is not None:
                edges[i, j] = edges[j, i] = True
                break
    require((edges.sum(1) == 37).all(), "Clique edges")
    names = tags[blocks[:, 0] // 32]
    require(np.array_equal(names, np.repeat(tags, 4)), "Component order")
    print("1024 sites,", len(blocks), "parts,", int(edges.sum() // 2), "edges")
    return names, edges


def flags(f):
    return roots[(B[roots, f] == 0) & (roots < (roots ^ f))]


def kernels(names, edges):
    n = len(names)
    a = np.stack([flags(f) for f in names])
    b = a ^ names[:, None]
    nbr = [np.flatnonzero(row).tolist() for row in edges]
    masks = [{} for _ in range(n)]
    for i in range(n):
        x, y = a[i, :, None], b[i, :, None]
        for j in nbr[i]:
            z, t = a[j], b[j]
            disjoint = (x != z) & (x != t) & (y != z) & (y != t)
            match = ((B[x, z] | B[y, t]) == 0) | ((B[x, t] | B[y, z]) == 0)
            masks[i][j] = adjacency_bits(disjoint & match)
    return a, masks


def search(names, edges):
    a, mask = kernels(names, edges)
    result = []
    calls = 0

    def visit(ground):
        nonlocal calls
        calls += 1
        i = -1
        count = 29
        for j, bits in enumerate(ground):
            if bits and bits.bit_count() < count:
                count = bits.bit_count()
                i = j
        if i < 0:
            result.append(tuple(assignment))
            return
        todo = ground[i]
        while todo:
            bit = todo & -todo
            todo ^= bit
            k = bit.bit_length() - 1
            nxt = ground.copy()
            nxt[i] = 0
            for j, options in mask[i].items():
                if nxt[j]:
                    nxt[j] &= options[k]
                    if not nxt[j]:
                        break
            else:
                assignment[i] = int(a[i, k])
                visit(nxt)

    assignment = [0] * len(a)
    visit([(1 << 28) - 1] * len(a))
    print(calls, "search nodes,", len(result), "solutions")
    z = np.array(result).reshape(-1, 32, 4)
    require(len(z) == 64 and (z == z[:, :, :1]).all(), "Frame constancy")
    return np.array(sorted(z[:, :, 0].tolist()))


def full_test(tags, codes, h=16, k=1):
    # A common orthogonal pair of directions suffices for each of the 64 solutions.
    require(len(codes) == 64 and len(np.unique(codes, axis=0)) == 64, "Catalog size")
    for a in codes:
        b = a ^ tags
        require((Q[a] == 1).all() and (Q[b] == 1).all() and (a < b).all(), "Catalog")
        x = np.where(B[a, k] == 0, a, b)
        y = x ^ tags
        require((B[x, k] == 0).all() and (B[y, h ^ k] == 0).all(), "Orientation")
        for r in x, y:
            require(len(np.unique(r)) == len(r), "Different lines")
            require((B[np.ix_(r, r)] <= B[np.ix_(tags, tags)]).all(), "Aligned roots")
    f = np.repeat(np.setdiff1d(singular, tags), 28)
    p = np.concatenate([flags(u) for u in f[::28]])
    q = p ^ f
    for a in codes:
        b = a ^ tags
        x, y = p[:, None], q[:, None]

        def ok(u, v):
            return (B[u, v] == 0) & (u != v)

        match = (ok(x, a) & ok(y, b)) | (ok(x, b) & ok(y, a))
        keep = (match | (B[f[:, None], tags] == 1)).all(1)
        require(np.array_equal(np.unique(f[keep]), sorted([k, h ^ k])), "Possible extra frames")
    print("Possible extra frames", sorted([int(k), int(h ^ k)]))


@lru_cache(None)
def catalog():
    _, _, W, _ = geometry()
    tags = domain(16, 1)
    names, graph = reduce_sites(tags, W)
    codes = search(names, graph)
    full_test(tags, codes)
    return tags, codes


if __name__ == '__main__':
    catalog()
