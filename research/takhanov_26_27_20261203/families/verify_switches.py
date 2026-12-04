"""Verify every choice of switch state, and optionally write one coordinate file."""
import argparse
from pathlib import Path
import numpy as np


def keys(rows):
    a = np.ascontiguousarray(rows, dtype=np.int8)
    return a.view(np.dtype((np.void, a.shape[1]))).ravel()


def bits_for(mask, size):
    return [(mask >> j) & 1 for j in range(size)]


def check(directory, dim, mask=None, output=None):
    with np.load(directory / f"base{dim}.npz") as base:
        integer = base["integer"]
        num = base["numerators"]
        den = base["denominators"]
    with np.load(directory / "switches.npz") as switches:
        sizes = switches["sizes"].tolist()
        u = switches["unpaired"]
        s = switches["paired"]
    if dim == 26:
        assert (u[:, 25] == 0).all() and (s[:, 25] == 0).all()
        u, s = np.delete(u, 25, axis=1), np.delete(s, 25, axis=1)
    assert sum(sizes) == len(s) == len(u)
    assert len(np.unique(keys(s))) == len(s)
    assert np.isin(keys(s), keys(integer)).all()
    fixed = integer[~np.isin(keys(integer), keys(s))]
    assert np.isin(keys(-fixed), keys(fixed)).all()
    assert not np.isin(keys(u), keys(fixed)).any()
    assert not np.isin(keys(-u), keys(fixed)).any()
    assert (np.sum(u.astype(np.int64)**2, axis=1) == 128).all()
    # Every comparison with an integral coordinate file is an exact integer operation.
    int64_u = u.astype(np.int64)
    for start in range(0, len(fixed), 2048):
        if (int64_u @ fixed[start:start+2048].T > 64).any():
            raise ValueError("A switch conflicts with the fixed coordinates")
    if len(den):
        assert np.all(int64_u.astype(object) @ num.astype(object).T <= 64 * den.astype(object))
    families = []
    pos = 0
    for size in sizes:
        a, b = s[pos:pos+size], u[pos:pos+size]
        pos += size
        assert np.isin(keys(-a), keys(a)).all()
        assert not np.isin(keys(-b), keys(b)).any()
        assert np.isin(keys(a), keys(np.concatenate([b,-b]))).all()
        t = b.astype(np.int64)
        g = t @ t.T
        np.fill_diagonal(g, 0)
        assert np.max(g) <= 64
        for other_a, other_b in families:
            # All four orientations can be chosen independently.
            for c in (a, b):
                for v in (other_a, other_b):
                    assert np.max(c.astype(np.int64) @ v.astype(np.int64).T) <= 64
                    assert not np.isin(keys(-c), keys(v)).any()
        families.append((a,b))
    # Every rational row in these files is genuinely nonintegral, so its
    # antipode, if present, must also be a rational row.
    def normalized(vec, denominator):
        divisor = int(np.gcd.reduce(np.r_[abs(vec), denominator]))
        return tuple((vec//divisor).tolist()) + (int(denominator//divisor),)
    rational = {normalized(row,q) for row,q in zip(num,den)}
    assert all(r[-1]>1 for r in rational)
    fixed_unpaired = sum(normalized(-row,q) not in rational for row,q in zip(num,den))
    counts = sorted({fixed_unpaired + sum(b*n for b,n in zip(bits_for(i,len(sizes)),sizes))
                     for i in range(2**len(sizes))})
    pop = len(integer) + len(num)
    print(f"{dim}D: {pop} points, {2**len(sizes)} labeled configurations, "
          f"{len(counts)} distinct counts of unpaired points ({counts[0]} to {counts[-1]})")
    if output is not None:
        if mask is None or not 0 <= mask < 2**len(sizes):
            raise ValueError("Mask outside the switch range")
        states = [f[b] for f,b in zip(families,bits_for(mask,len(sizes)))]
        np.savez_compressed(output, integer=np.concatenate([fixed]+states),
                            numerators=num, denominators=den)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dimension", type=int, choices=[26,27])
    p.add_argument("--mask", type=int)
    p.add_argument("--output", type=Path)
    opt = p.parse_args()
    if (opt.mask is not None or opt.output is not None) and (opt.dimension is None or opt.mask is None or opt.output is None):
        p.error("Generating a member requires --dimension, --mask and --output together")
    for d in ([opt.dimension] if opt.dimension else [26,27]):
        check(Path(__file__).parent,d,opt.mask,opt.output)
