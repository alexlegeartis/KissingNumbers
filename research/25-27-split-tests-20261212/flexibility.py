"""Verify the third 25D equator and a simultaneous deformation with free points."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "25-27-centres-and-frames-20261212"))
import centres

exact = centres.exact


def color(x):
    """First-fit coloring of the equatorial contacts in lexicographic order."""
    out = np.full(len(x), -1, np.int32)
    y = x.astype("f")
    assert np.abs(x).max() <= 4
    # Products are integral and accumulate exactly in binary32.
    for start in range(0, len(x), 256):
        block = y[start:start+256]
        dot = block @ y[:start+len(block)].T
        for i, row in enumerate(dot, start):
            neighbors = out[:i][row[:i] == 16]
            used = np.bincount(neighbors)
            out[i] = np.argmin(np.append(used, 0))
            assert not np.any(neighbors == out[i])
    return out


def spanning(x):
    """Find 24 independent fixed vectors by elimination modulo 1009."""
    a = x[:1024].copy() % 1009
    for i in range(24):
        j = i + np.flatnonzero(a[i:, i])[0]
        a[[i, j]] = a[[j, i]]
        a[i] = a[i] * pow(int(a[i, i]), -1, 1009) % 1009
        a[i+1:] = (a[i+1:] - a[i+1:, i, None]*a[i]) % 1009
    assert np.all(a.diagonal() == 1)


def signature(points):
    # Sign chosen to use the sum of omitted shell vectors as in the search.
    u = -points.sum(0)
    h = points @ u
    return [int(u @ u), int(h.max()), int(sum(h == h.max()))]


def check():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    path = HERE / "exchange25.json"
    raw = path.read_bytes()
    cert = json.loads(raw)
    prior = json.loads((centres.HERE / "data/centres25.json").read_bytes())
    assert cert["classes"] == prior["classes"]
    assert cert["local_owners"][:-1] == prior["local_owners"][:-1]
    old = prior["local_owners"][-1]
    added = cert["local_owners"][-1]
    assert len({tuple(old), tuple(added), centres.RESTORED}) == 3

    shell, _ = exact.independent_shell()
    co, den, removed, label, circle, m, group = exact.reconstruct(cert, set(shell))
    assert len(removed) == 2001 and len(co) == 3036 and len(label) == 2913
    for row, d in zip(co, den):
        assert exact.field_dot(row, row) == [32*d*d, 0, 0, 0]
    for k in range(3):
        part = m[group == k]
        assert np.triu(part @ part.T, 1).max() <= 16
    bulk = np.array(sorted(set(shell)-removed), np.int64)
    assert len(bulk)+len(co) == cert["points"] == 197595
    lo, hi = map(np.array, zip(*(exact.enclosure(row, d) for row, d in zip(co, den))))
    centres.margin_check(lo, hi, bulk, label, circle)
    # All circle tails have absolute value greater than 2^-11.
    cutoff = exact.SCALE
    assert np.all((2048*lo[:2913, 24] > cutoff) | (2048*hi[:2913, 24] < -cutoff))
    shell_set = set(shell)
    shell = np.asarray(shell, np.int64)
    assert np.array_equal(shell.T @ shell, np.eye(24, dtype=int)*262080)
    assert 262080//32 > len(removed)+len(co)
    signatures = []
    for missing in [centres.RESTORED, old, added]:
        adj = (removed - {tuple(added)}) | {tuple(missing)}
        assert len(adj) == 2001 and adj <= shell_set
        eq = np.array(list(shell_set-adj), np.int64)
        assert eq.shape == bulk.shape
        signatures.append(signature(eq))
    assert signatures == [[95664, 1144, 3], [95696, 1144, 3], [95664, 1144, 2]]

    exposed = np.concatenate([(b.astype("f") @ m.T.astype("f")).max(1) < 32
                              for b in np.array_split(bulk, 100)])
    assert sum(exposed) == 76320
    spanning(bulk[~exposed])
    colors = color(bulk[exposed])
    levels = int(colors.max()//2) + 1
    parameters = 24*(len(colors)+len(co)-len(label)) + len(label)
    return dict(points=cert["points"], sha256=sha256(raw).hexdigest(),
                replacing=list(centres.RESTORED), replacement=added,
                shell_signatures=signatures, fixed_equator=int(sum(~exposed)),
                released=len(colors), colors=int(colors.max())+1, levels=levels,
                unit_height_min_power=34+2*(levels-1), parameters=parameters)


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
