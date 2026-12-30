"""Small-head orbits, bound aggregation and the existing 46-fibre witness."""
from pathlib import Path
from itertools import product, combinations
import subprocess

HERE = Path(__file__).resolve().parent
S = [tuple(a*(i == j) for j in range(5)) for i in range(5) for a in [-2, 2]]
S += list(product([-1, 1], repeat=5))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def gate(a, b, p):
    # Both vectors are doubled. A cross-colour comparison is the same as p=1.
    return 4*(192 + dot(a, b) - 16*p)**2 <= (352+dot(a, a))*(352+dot(b, b))


def reps(k):
    def flips(x):
        for j in range(5):
            yield x[:j]+(-x[j],)+x[j+1:]
        for j in range(4):
            yield x[:j]+(x[j+1], x[j])+x[j+2:]
    maps = list(zip(*(list(flips(x)) for x in S)))
    todo = {u for u in combinations(S, k) if all(gate(a, b, 1) for a, b in combinations(u, 2))}
    # Sort lexicographically in the initial set and all images.
    todo = {tuple(sorted(u)) for u in todo}
    while todo:
        seed = min(todo)
        yield seed
        todo.remove(seed)
        stack = [seed]
        while stack:
            u = stack.pop()
            for f in maps:
                nxt = tuple(sorted(f[S.index(x)] for x in u))
                if nxt in todo:
                    stack.append(nxt)
                    todo.remove(nxt)


def prefix(x, y):
    return sum((a == b) - (a == (b ^ 4)) for a,b in zip(divmod(x,8),divmod(y,8)))


def run(exe):
    small = []
    for a, b in product(S, repeat=2):
        assert not gate(a, b, 0)
        if a == b:
            assert not gate(a, b, 1)
    for k in range(1,5):
        for u in reps(k):
            small.append(' '.join(map(str, (k, *sum(u, ())))))
    assert len(small) == 114
    subprocess.run([exe], input='\n'.join(small)+'\n', text=True, check=True)
    cap = [25, 19, 14, 8, 6]
    upper = max(sum(T) + min(40, sum(cap[t] for t in T)) for T in product(range(5), repeat=3))
    assert upper == 46
    pts = []
    for line in (HERE.parent/'dim93-z8-split-d5-heads'/'witness.txt').read_text().splitlines():
        c, p, *x = map(int, line.split())
        assert c in range(3) and p in range(64) and len(x) == 5
        a = tuple(2*t for t in x)
        assert sorted(map(abs, a)) == [0,0,0,4,4] or a in S
        assert gate(a, a, 2)
        pts.append((c,p,a))
    assert len(pts) == len({(c,p) for c,p,_ in pts}) == upper
    assert all(gate(x, y, prefix(p,q) if c == d else 1)
               for (c,p,x), (d,q,y) in combinations(pts,2))
    print('93D  exact palette maximum with arbitrary recolouring', upper)


if __name__ == '__main__':
    import os
    import shlex
    import subprocess
    import tempfile
    from pathlib import Path

    if not __debug__:
        raise SystemExit('Enable Python assertions')
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(__file__).with_suffix('.cpp')
        exe = Path(tmp)/src.stem
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')), '-std=c++17',
                        '-O3', '-march=native', str(src), '-o', str(exe)], check=True)
        run(exe)
