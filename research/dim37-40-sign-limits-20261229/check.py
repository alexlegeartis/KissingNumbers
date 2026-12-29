"""Finite tests for changing the signed layers of the 37D through 40D constructions."""
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

import numpy as np


BASE = Path(__file__).resolve().parents[2] / "verifications/improved"
DATA = json.loads((BASE / "dim38-40-two-projective-lines/dense.json").read_text())
GEN = DATA["generators"]
SIGNS = run_path(str(BASE / "dim38-40-projective-sign-layers/verify.py"))


def require(condition, label):
    if not condition:
        raise ValueError(label)


def mask(indices):
    return sum(1 << i for i in indices)


def bits(m):
    return [i for i in range(m.bit_length()) if m >> i & 1]


def basis(generators):
    rows = {}
    for x in generators:
        while x:
            j = x.bit_length() - 1
            if j not in rows:
                rows[j] = x
                break
            x ^= rows[j]
    return rows


def quotient(generators, support):
    """Minimum binary distance in every coset after projection onto support."""
    rows = basis(x & support for x in generators)
    free = [j for j in bits(support) if j not in rows]

    def syndrome(x):
        x &= support
        for j in sorted(rows, reverse=True):
            if x >> j & 1:
                x ^= rows[j]
        return sum(((x >> j) & 1) << i for i, j in enumerate(free))

    def lift(x):
        return mask(free[i] for i in bits(x))

    dist = np.full(1 << len(free), 99, dtype=np.int16)
    dist[0] = 0
    indices = np.arange(len(dist))
    for j in bits(support):
        dist = np.minimum(dist, 1 + dist[indices ^ syndrome(1 << j)])
    return dist, syndrome, lift


def check37():
    data = json.loads((BASE / "dim34-38-signed-support-extensions/d37.json").read_text())
    change = json.loads((BASE / "dim37-two-octad-extension/exchange.json").read_text())
    supports = (set(data["full"]) - set(change["remove"])) | set(change["add"])
    require(len(supports) == 2624, "37D support list")
    permitted = []
    for i in range(1, 5):
        for j in range(i):
            pair = (1 << i) | (1 << j)
            for k in range(4):
                body = ((1 << 32) - 1) ^ (255 << (8*k))
                if all((s & body).bit_count() + 2 * ((s >> 32) & pair).bit_count() <= 8
                       for s in supports):
                    permitted.append((i, j, k))
    actual = set()
    for row, gen in data["dense"]:
        tail = [i for i, x in enumerate(row[32:]) if x]
        if tail:
            j, i = tail
            k = next(t for t in range(4) if not row[8*t])
            actual.add((i, j, k))
            require(len(gen) == 12, "37D bank dimension")
    require(len(permitted) == 8 and set(permitted) == actual, "37D profiles")
    print("37D  8 admissible profiles out of 40 under the absolute octad test")


def check38():
    line = run_path(str(BASE / "dim38-projected-line/verify.py"))["LINE"]
    complement = ((1 << 36) - 1) ^ mask(line[:17])
    dist, _, _ = quotient(GEN, complement)
    require(max(dist) == 2, "38D complement covering radius")
    print("38D  radius 2 on the 19 remaining body axes")


def cross_polytopes():
    """Enumerate the six offsets up to translation and signed head-axis permutations."""
    dist, syn, lift = quotient(GEN, (1 << 36) - 1)
    near = np.flatnonzero(dist == 8)
    require(len(near) == 1781 and max(dist) == 8, "36-bit coset distances")
    edges = dist[near[:, None] ^ near] == 8
    for i, a in enumerate(near):
        # The first axis is (0,z). Choose the least of the four other labels as a.
        # The two other axes are (a,b) and (c,d), with c < d.
        adjacent = np.flatnonzero(edges[i])
        for k, l in combinations(adjacent[adjacent > i], 2):
            c, d = near[[k, l]]
            if dist[c ^ d] < 6:
                continue
            candidates = np.flatnonzero(edges[k] & edges[l] & (dist[near ^ a] >= 6))
            for j in candidates[candidates > i]:
                b = near[j]
                z = near ^ a
                z = z[(dist[z] >= 6) & (dist[z ^ b] == 8) &
                      (dist[z ^ c] == 8) & (dist[z ^ d] == 8)]
                for v in z:
                    yield tuple(lift(int(y)) for y in (0, v, a, b, c, d))


def seven_pairs():
    _, syn, _ = quotient(GEN, (1 << 36) - 1)
    dual = [mask(j for j in range(36) if syn(1 << j) >> i & 1) for i in range(20)]
    words = np.zeros(1, dtype=np.int64)
    for v in dual:
        words = np.concatenate((words, words ^ v))
    require(len(basis(dual)) == 20 and len(basis(GEN)) == 16, "dual rank")
    sevens = [v for v in words.tolist() if v.bit_count() == 7]
    require(len(sevens) == 77, "weight-seven checks")
    frames = list(cross_polytopes())
    require(len(frames) == len(set(frames)) == 21, "39D frames")
    pairs = set()
    for frame in frames:
        allowed = [x for x in sevens if all((x & v).bit_count() % 2 == 0 for v in frame)]
        choices = [(x, y) for x, y in combinations(allowed, 2) if not x & y]
        require(len(choices) == 1, "disjoint parity checks")
        pairs.add(tuple(sorted(choices[0])))
    require(len(pairs) == 1, "common seven-sets")
    u, v = pairs.pop()
    return u | v, frames


def check39():
    body, frames = seven_pairs()
    outside = (1 << 36) - 1 - body
    w, s, _ = quotient(GEN, outside)
    for frame in frames:
        offsets = np.array([s(x) for x in frame])
        require(w[np.arange(len(w))[:, None] ^ offsets].min(1).max() == 2,
                "39D second line")
    for extra in combinations(bits(outside), 3):
        dist, syn, _ = quotient(GEN, body | mask(extra))
        require(max(dist) == 2, "39D first line")
        if len(dist) == 4:
            # There are only the two seven-set checks. Deleting any one of
            # their positions destroys a check and leaves radius at most one.
            continue
        # Puncturing permits addition of either omitted bit in the full quotient.
        columns = [syn(1 << j) for j in bits(body) + list(extra)]
        for i, j in combinations(range(17), 2):
            if i >= 14:
                continue
            a, b = columns[i], columns[j]
            free = np.array([0, a, b, a ^ b])
            require(dist[np.arange(len(dist))[:, None] ^ free].min(1).max() <= 1,
                    "15 body axes without both checks")
    # With one extra body position, distance two forces both odd checks.
    for j in bits(outside):
        require(len(quotient(GEN, body | (1 << j))[0]) == 4, "15-bit projection rank")
    frame = np.array(SIGNS["FRAME"], dtype=np.int64)
    den = SIGNS["DEN"]
    tails = [t for t in product((-1, 1), repeat=3)
             if 4 * (11*den + 2*max(abs(frame @ t)))**2 <= 18 * 40 * den**2]
    require(len(tails) == 4 and all(t[0] == t[1] for t in tails), "allowed cube vertices")
    print("39D  21 offset lists  1 common pair of checks  1,024 sign points maximum")


def check40():
    for line in SIGNS["LINES40"]:
        prefixes = set()
        for pair in combinations(line[16:], 2):
            order = tuple(line[:16]) + pair
            support = mask(order)
            allowed = np.arange(1 << 18, dtype=np.uint32)
            for row, gen in DATA["banks40"]:
                common = support & mask(i for i, x in enumerate(row) if x)
                offset = mask(i for i, x in enumerate(row) if x < 0)
                dist, syn, _ = quotient(gen, common)
                labels = np.full(len(allowed), syn(offset), dtype=np.uint32)
                for j, k in enumerate(order):
                    labels ^= ((allowed >> j) & 1) * syn(1 << k)
                allowed = allowed[common.bit_count() - 2*dist[labels] <= 12]
            prefixes.update(map(int, np.unique(allowed & 65535)))
        require(len(prefixes) == 8192, "40D prefix count")
        # Translate the four vectors 0, e0+e1, e0+e2, e0+e3 to partition
        # each fixed-parity four-bit layer into two diameter-two sets.
        for p in prefixes:
            require(all(p ^ m in prefixes for m in (3, 5, 9)), "four-bit layer")
        groups = {(p >> 4, (p & 15).bit_count() % 2, ((p & 14).bit_count() >= 2))
                  for p in prefixes}
        require(len(groups) == 2048, "40D anticode partition")
    print("40D  2,048 sign points per line maximum with the first 16 axes fixed")


if __name__ == "__main__":
    check37()
    check38()
    check39()
    check40()
