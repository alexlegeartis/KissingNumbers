"""Generate all diameter-three maximal families after fixing a pair."""
from collections import Counter
from itertools import product
from math import comb
from subprocess import run as invoke


def dist(a, b):
    return sum(x != y for x, y in zip(a, b, strict=True))


def families():
    u, v = (0,0,0,0,0), (1,1,1,0,0)
    X = [a for a in product(range(3), repeat=5)
         if a not in (u,v) and max(dist(a,u),dist(a,v)) <= 3]
    adj = {a: {b for b in X if 0 < dist(a,b) <= 3} for a in X}

    def visit(kept, possible, removed):
        if len(kept)+len(possible) < 17:
            return
        if not (possible or removed):
            yield kept
            return
        # Bron-Kerbosch maximal clique enumeration with a pivot.
        pivot = max(sorted(possible | removed), key=lambda x: len(adj[x] & possible))
        for y in sorted(possible - adj[pivot]):
            yield from visit(kept+[y], possible & adj[y], removed & adj[y])
            possible.remove(y)
            removed.add(y)
    yield from visit([u,v], set(X), set())


def run(exe):
    L = list(families())
    assert Counter(map(len, L)) == {17:78, 23:24, 27:7}
    assert sum(comb(len(f)-2, 15) for f in L) == 24183734
    rows = []
    for group in L:
        rows.append(str(len(group)))
        for x in group:
            rows.append(' '.join(str(dist(x,y)) for y in group))
    invoke([exe], input='\n'.join(rows)+'\n', text=True, check=True)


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
