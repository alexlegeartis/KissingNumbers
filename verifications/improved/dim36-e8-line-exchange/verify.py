"""Construct a kissing configuration in dimension 36 from an exchange list."""

import argparse
import json
import runpy
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROOFS = HERE.parent
V = runpy.run_path(str(PROOFS / "dim36-e8-reoriented-triangles/verify.py"))
S = runpy.run_path(str(PROOFS / "dim32-e8-split-triangles/verify.py"))
pk = V["packets"]
groups = pk["E8"]["alphabet"]()
mx, lengths = pk["products"](groups)
pk["METRIC"][36] = np.eye(4, dtype=np.int32)
base0, counts = V["build"]()
adapted, _ = V["extend"](base0, counts, groups.copy(), mx, lengths)

T = np.array(
    [
        r[:4]
        for r in base0
        if not any(r[4:]) and 0 in r[:4] and sum(j != 0 for j in r[:4]) == 3
    ]
)
equal = np.array([r for r in T if any(0 < j < 16 for j in r)])
opts = np.array([o for o in S["forms"]["choices"]() if len(o) == 2])
F = np.array([r[:4] for r in base0 if not any(r[4:]) and not 0 in r[:4]])
lines = np.array(list(V["lines"]()) + [(0,) * 4])
B = np.array(
    [
        r
        for r in adapted
        if r[:4].count(0) == 1 and any(r[4:]) and next(v for v in r[4:] if v) > 0
    ]
)
B = np.column_stack([B[:, :4], (B[:, None, 4:] == lines).all(2).argmax(1)])
old = np.vstack([np.column_stack([F, np.full(len(F), 12)]), B])
assert (
    len(T) == 5520
    and len(equal) == 480
    and len(F) == 2960
    and len(B) == 7584
    and len(opts) == 1680
)
dirs = S["Orientations"](groups)


check = runpy.run_path(str(PROOFS / "dim31-35-e8-exchanges/verify.py"))
check["PACKETS"]["METRIC"][36] = np.eye(4, dtype=np.int32)


def construct(U, export=None):
    groups0 = groups.copy()
    changed = 0
    relocated = 0
    cache = {}

    # A set bit retains both signs of one heavy direction.
    def group(h, mask):
        if mask == 255:
            return h
        if (h, mask) not in cache:
            v = dirs.rays[h][[p for p in range(8) if mask >> p & 1]]
            cache[h, mask] = len(groups0)
            groups0.append(np.concatenate([v, -v]))
        return cache[h, mask]

    rows = list(S["base_products"]())
    for w in equal:
        i = next(k for k in range(4) if 0 < w[k] < 16)
        h = int(w[i])
        a = next(int(r) for r in w if r > 15)
        missed = next(k for k in range(4) if not w[k])
        free = 255
        for j in [missed] + [k for k in range(4) if k not in (missed, i)]:
            if not free:
                break
            m = sum(mx[a, U[:, k]] for k in range(4) if k not in (i, j))
            allowed = (dirs.dots[h][U[:, i]] + m[:, None]).max(0) <= 16
            z = int(sum(1 << p for p in np.where(allowed)[0])) & free
            if z:
                rows.append(
                    tuple(
                        group(h, z) if k == i else 0 if k == j else a for k in range(4)
                    )
                )
                if j != missed:
                    relocated += z.bit_count()
                free ^= z
        changed += free.bit_count()
    print("changed equal", relocated, "lost equal", changed)

    def pair(vertices, j, k):
        return sum(mx[x, y] for x, y in zip(vertices[j], vertices[k])) <= 16

    # Each ordered pair of roots specifies a directed edge. A cycle fills
    # three edges. If neither full cycle fits, try every compatible subset.
    for t in opts:
        i, h, bad = dirs.forbidden(t, U)
        vertices = t.reshape(6, 4)
        a, b = map(int, np.bitwise_or.reduce(bad, axis=1))
        masks = [0] * 6
        for p in range(8):
            if not a >> p & 1:
                chosen = range(3)
            elif not b >> p & 1:
                chosen = range(3, 6)
            else:
                good = []
                for j, w in enumerate(vertices):
                    z = dirs.dots[h][U[:, i], p] + sum(
                        mx[w[k], U[:, k]] for k in range(4) if k != i
                    )
                    if z.max() <= 16:
                        good.append(j)

                chosen = next(
                    c
                    for size in (3, 2, 1, 0)
                    for c in combinations(good, size)
                    if all(pair(vertices, j, k) for j, k in combinations(c, 2))
                )
                changed += 3 - len(chosen)
            for j in chosen:
                masks[j] |= 1 << p
        for j, w in enumerate(vertices):
            if masks[j]:
                rows.append(
                    tuple(
                        group(h, masks[j]) if k == i else int(v)
                        for k, v in enumerate(w)
                    )
                )
    rows = [w + (0,) * 4 for w in rows]
    for u in U:
        for s in (1,) if u[4] == 12 else (1, -1):
            rows.append(tuple(u[:4]) + tuple(s * lines[u[4]]))
    rows += [w for w in base0 if any(w[4:]) and w[:4].count(0) != 1]
    print(
        "records",
        len(rows),
        "dropped",
        changed,
        "Q",
        len(U),
        "proposed",
        24000 + 5520 * 64 + len(U) * 16 - 8 * changed + 1560,
        flush=True,
    )
    assert len(rows) == CLAIM["products"] and changed == 32
    total = check["products"](36, groups0, rows)
    print("verified", total, flush=True)
    if export:
        export = Path(export)
        export.mkdir(exist_ok=False)
        check["BLOCK"]["export"](export, 36, rows, groups0)
        digest = sha256((export / "d36.bin").read_bytes()).hexdigest()
        print("SHA256", digest)
        assert digest == CLAIM["raw_int8_sha256"]
    return total


[CLAIM] = json.loads((HERE / "claims.json").read_text())


def changes(path):
    words = {bytes(map(int, row)).hex() for row in old}
    delta = Counter()
    for entry in path.read_text().splitlines():
        sign, code = entry[0], entry[1:]
        assert (
            sign in ("+", "-") and len(code) == 10 and bytes.fromhex(code).hex() == code
        )
        delta[sign] += 1
        if sign == "-":
            words.remove(code)
        else:
            assert code not in words
            words.add(code)
    assert delta == {"+": 164, "-": 137}
    return np.array(
        sorted([list(bytes.fromhex(t)) for t in words], key=lambda t: (t[4] != 12, t))
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--export", type=Path, help="New directory for the raw coordinates"
    )
    args = parser.parse_args()
    U = changes(HERE / "exchange36.txt")
    counts = np.bincount(U[:, 4])
    print("Root products by tail, with no tail last", counts.tolist())
    assert counts.tolist() == [512, 512] + [694] * 8 + [512, 512, 2971]
    total = construct(U, args.export)
    assert counts.tolist() == CLAIM["triples"] + [CLAIM["four_root_products"]]
    assert total == CLAIM["lower_bound"] == 547720
    assert total - CLAIM["comparison"] == CLAIM["gain"]
    assert CLAIM["pairs"] == total * (total - 1) // 2
    print("PASS 36D", total, "points")
