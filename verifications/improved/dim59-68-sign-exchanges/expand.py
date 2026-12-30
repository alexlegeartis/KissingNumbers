"""Expand the six orbit files to the project's standard parity certificates."""
from pathlib import Path
import gzip
import struct

ROOT = Path(__file__).resolve().parent
FULL = (1 << 64) - 1
TAIL = 3 << 64
TAGS = (2422, 5073, 6823)


def translate(x, t):
    """Permute body coordinates by k -> k XOR t. Keep the two tail sites."""
    for s in (1, 2, 4, 8, 16, 32):
        if t & s:
            mask = FULL // ((1 << s) + 1)
            x = (x & TAIL) | ((x & mask) << s) | ((x >> s) & mask)
    return x


def sites(x):
    return [k for k in range(66) if (x | TAIL) >> k & 1]


def face(x, f):
    assert 0 <= f < (1 << 16) and f.bit_count() == 8
    return sum(1 << j for i, j in enumerate(sites(x)) if f >> i & 1)


def expand(d, u):
    path = ROOT / 'orbits' / f'{d}-{u}.txt'
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
    reps = rows[:180]
    assert len(reps) == 180
    masks = set()
    for x, k in reps:
        assert 0 <= x <= FULL and x.bit_count() == 14
        assert k in ((0, 2) if d == 67 else (0, 1, 2))
        masks.update(translate(x, t) for t in range(64))
    assert len(masks) == 180 * 64
    edges = [[] for _ in reps]
    seen = set()
    for i, j, t, f, g, p in rows[180:]:
        assert 0 <= j < i < 180 and 0 <= t < 64 and p in (0, 1)
        assert (i, j, t) not in seen
        seen.add((i, j, t))
        x, k = reps[i]
        y, h = reps[j]
        assert k == h < 2
        z = face(x, f)
        assert translate(z, t) == face(y, g)
        assert (x & translate(y, t)).bit_count() == 8
        edges[i].append((j, t, z, p))
    for k in range(d - 66):
        name = f'pairs{u}' if d == 67 else f'split{u}{k}'
        buf = bytearray()
        index = {}
        for i, (x, h) in enumerate(reps):
            if k != h:
                continue
            for s in range(64):
                y = translate(x, s)
                pos = sites(y)
                buf += struct.pack('<QH', y, len(edges[i]))
                for j, t, z, p in edges[i]:
                    a = translate(z, s)
                    subset = sum(((a >> r) & 1) << l for l, r in enumerate(pos))
                    buf += struct.pack('<HHB', index[j, s ^ t], subset, p)
                index[i, s] = len(index)
        yield name, buf



def write_banks(folder):
    for d in (67, 68):
        for u in TAGS:
            for name, buf in expand(d, u):
                (folder / (name + '.gz')).write_bytes(gzip.compress(buf, mtime=0))
