"""One transversal and one order-three isometry for the 94-dimensional code."""
from itertools import combinations, product
from pathlib import Path
import json

# Compressed row coordinates (a,b,c,d,e,f) have metric diag(3,1,1,1,1,1).
A = [
    (0, 2, 0, 0, 2, 0), (0, 2, 0, 0, 0, 2),
    (1,-1, 1,-1, 1, 1), (1, 1, 1,-1, 1,-1),
    (0, 0, 0,-2, 0, 2), (0, 0, 0,-2, 2, 0),
    (0, 2, 2, 0, 0, 0), (0, 0, 2, 0, 0, 2),
]
B = [
    (0, 0, 0, 2, 2, 0), (1, 1,-1, 1,-1, 1),
    (1,-1,-1, 1, 1, 1), (1, 1,-1,-1,-1,-1),
]
T = [
    (-1, 3, 0, 0, 0, 0), (-1,-1, 0, 0, 0, 0),
    ( 0, 0,-1,-1, 1, 1), ( 0, 0, 1,-1, 1,-1),
    ( 0, 0,-1,-1,-1,-1), ( 0, 0,-1, 1, 1,-1),
]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def neg(x):
    return tuple(-a for a in x)


def rotate(x):
    y = [dot(x, c) for c in zip(*T)]
    assert all(v % 2 == 0 for v in y)
    return tuple(v//2 for v in y)


def lift(x):
    a, b, c, d, e, f = x
    return (a, -a, b, c, -a, d, e, f)


def build():
    W = [3, 1, 1, 1, 1, 1]
    for i, j in product(range(6), repeat=2):
        assert dot([a*w for a, w in zip(T[i], W)], T[j]) == 4*W[i]*(i == j)
        assert dot(T[i], [r[j] for r in T]) + 2*T[i][j] + 4*(i == j) == 0
    rows = [A, [neg(A[j ^ 4]) for j in range(8)], B + [neg(x) for x in B]]
    ans = []
    for color in range(3):
        for i, row in enumerate(rows):
            for j, x in enumerate(row):
                for _ in range(color):
                    x = rotate(x)
                ans.append(dict(color=color, prefix=[i, j], head=list(lift(x))))
    return ans


def roots():
    R = set()
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            h = [0]*8
            h[i], h[j] = a, b
            R.add(tuple(h))
    R.update(h for h in product((-1, 1), repeat=8) if sum(h) % 4 == 0)
    return {h for h in R if h[1] == h[4] == -h[0]}


def alphabets():
    A = [tuple((-1)**((u//4) ^ ((u & 1)*x) ^ ((u//2 % 2)*y))
               for x, y in product(range(2), repeat=2)) for u in range(8)]
    B = [(-x[0],) + x[1:] for x in A]
    C = [tuple((2 if u < 4 else -2)*(i == u % 4) for i in range(4)) for u in range(8)]
    return [A, B, C]


def check(records):
    assert len(records) == 72
    assert {tuple(r['head']) for r in records} == roots()
    assert {(r['color'], *r['prefix']) for r in records} == set(product(range(3), range(3), range(8)))
    D = alphabets()
    for c, e, u, v in product(range(3), range(3), range(8), range(8)):
        p = dot(D[c][u], D[e][v])
        if c == e:
            assert p == 4*((u == v) - (u == (v ^ 4)))
        else:
            assert abs(p) == 2
    for r in records:
        h = r['head']
        # The physical order of the last six slots is b,c,d,e,f,sqrt(3)*a.
        assert dot(h, h) == 8 and 3*h[0]**2 <= 4
        assert max(map(abs, h)) <= 2 and sum(abs(h[k]) for k in (2, 3, 5, 6)) <= 4
        assert 48 - 2*4 + dot(h, h) == 48
    same = cross = 0
    for r, s in combinations(records, 2):
        c, e = r['color'], s['color']
        h = dot(r['head'], s['head'])
        if c == e:
            p = sum(dot(D[c][u], D[e][v]) for u, v in zip(r['prefix'], s['prefix']))
            assert 48 - p + h <= 48
            same += 1
        else:
            assert 22*2 + h <= 48
            cross += 1
    assert (same, cross) == (828, 1728)
    return len(records)*8**10


if __name__ == '__main__':
    data = build()
    assert check(data) == 77309411328
    assert data == json.loads(Path(__file__).with_name('heads94.json').read_text())
    print('72 roots, 828 within-colour pairs, 1728 cross-colour pairs, 77309411328 dense points')
