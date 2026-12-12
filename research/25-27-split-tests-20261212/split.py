"""Find mixed Leech sites permitting a transverse split test in 26D and 27D."""
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "25-27-centres-and-frames-20261212"))
import frames

I = frames.I
J = frames.J
keys = frames.old.midpoint.keys


def square(a):
    return (a*a).sum(1)


def load(d, folder, shell):
    (source, _), (fixed, _), groups = frames.read(d, folder)
    pair_counts = []
    for pool in [source, fixed]:
        rows = pool[(square(pool[:, 24:]) == 0) & (square(pool[:, I]) == 64), :24]
        opposite = rows.copy()
        opposite[:, J] *= -1
        paired = rows[np.isin(keys(opposite), keys(rows))]
        heads, counts = np.unique(paired[:, I], axis=0, return_counts=True)
        assert counts.min() >= 4 and np.isin(keys(rows[:, I]), keys(heads)).all()
        pair_counts.append(int(counts.min()//2))
    for group in groups:
        for option, _ in group:
            mixed = option[(square(option[:, 24:]) == 0) & (square(option[:, I]) == 64)]
            assert np.isin(keys(mixed[:, I]), keys(heads)).all()
    # Work with just the integer rows present in both the source and
    # every member of the corresponding switch family.
    fixed = fixed[np.isin(keys(fixed), keys(source))]
    eq = fixed[square(fixed[:, 24:]) == 0, :24]
    outside = shell[square(shell[:, I]) == 32]
    assert len(outside) == 122880 and np.isin(keys(outside), keys(eq)).all()
    mixed = eq[square(eq[:, I]) == 64]
    assert np.isin(keys(mixed), keys(shell)).all()
    lifts = fixed[(square(fixed[:, I]) == 32) & (square(fixed[:, J]) == 64)]
    assert np.all(square(lifts[:, 24:]) == 32)
    return dict(mixed=mixed, lifts=lifts, source=source,
                pairs=min(pair_counts))


def transverse_guards(lifts, p, b, d):
    """For every diagonal line find a body with both tail signs and products >=32."""
    opposite = lifts.copy()
    opposite[:, 24:] *= -1
    lifts = lifts[np.isin(keys(opposite), keys(lifts))]
    signs = lifts[:, 24:]
    expect = {tuple(t) for t in np.ndindex(*(3,)*(d-24)) if sum(x != 1 for x in t) == 2}
    assert not np.any(signs % 4) and set(map(tuple, signs//4+1)) == expect
    ok = np.ones((len(p), len(b[0])), bool)
    for t in np.unique(signs, axis=0):
        if t[np.flatnonzero(t)[0]] < 0:
            continue
        x = lifts[(signs == t).all(1)]
        # Products are exact in binary32. Use the small octad table first.
        possible = p.astype("f") @ x[:, I].T.astype("f") >= 32
        j = x[:, J].astype("f")
        for i in range(len(p)):
            hit = b[i].astype("f") @ j[possible[i]].T >= 32
            ok[i] &= hit.any(1)
    return ok


def shell_structure(shell):
    mixed = shell[square(shell[:, I]) == 64]
    p, ind = np.unique(mixed[:, I], axis=0, return_inverse=True)
    rows = mixed[np.argsort(ind)].reshape(len(p), -1, 24)
    assert rows.shape == (2160, 32, 24)
    assert np.all(rows[:, :, I] == p[:, None])
    b = rows[:, :, J]
    assert np.all(np.isin(b @ b.transpose(0, 2, 1), [-64, 0, 64]))
    _, labels = np.unique(np.sort(keys(b.reshape(-1, 16)).reshape(-1, 32), axis=1),
                          axis=0, return_inverse=True)
    assert np.array_equal(np.bincount(labels), np.full(135, 16))
    return p, rows, b, labels


def moments(p, rows, b, keep):
    """Check all tangent second moments and count the surviving opposite contacts."""
    n = len(p)
    out = np.empty((n, 32, len(keep)), int)
    # For each of the 64 octad heads making product 48, take the
    # complementary heads making product 16.
    a, j = np.nonzero(p @ p.T == 48)
    assert np.array_equal(np.bincount(a), np.full(n, 64))
    ix = j.reshape(n, 64)
    selected = np.stack(keep, axis=-1)
    for start in range(0, n, 8):
        chunk = slice(start, start+8)
        q = rows[ix[chunk]].reshape(-1, 2048, 24)
        eligible = b[chunk].astype("f") @ q[:, :, J].transpose(0, 2, 1).astype("f") == 16
        assert np.all(eligible.sum(2) == 1024)
        l, _, v = np.nonzero(eligible)
        u = rows[chunk].reshape(-1, 24)
        neighbors = q[l, v].reshape(len(u), 1024, 24)
        # u-v is a Leech lattice difference of squared norm 128,
        # hence is in the shell. Its octad norm is 64+64-2*48 = 32.
        h = (u[:, None]-2*neighbors).astype("f")
        w = u.copy()
        w[:, J] *= -1
        # The coordinates below are <= 24. All products and partial sums
        # fit in binary32 exactly (1024*24^2 < 2^24).
        assert np.all(abs(u) <= 8) and np.all(abs(neighbors) <= 8)
        expected = 16384*np.eye(24, dtype=np.int32) + 128*(
            w.astype("i4")[:, :, None]*w[:, None, :] - u.astype("i4")[:, :, None]*u[:, None, :])
        assert np.array_equal(h.transpose(0, 2, 1) @ h, expected)
        assert np.array_equal(h.sum(1), -512*w.astype("i4"))
        mask = selected[ix[chunk]].reshape(-1, 2048, len(keep))
        out[chunk] = mask[l, v].reshape(-1, 32, 1024, len(keep)).sum(2)
    return out


def check(folder):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    shell = frames.old.midpoint.build().astype(np.int16)*2
    assert shell.shape == (196560, 24) and np.all(square(shell) == 128)
    p, rows, b, labels = shell_structure(shell)
    base = rows.reshape(-1, 24)
    lookup = keys(base)
    assert len(np.unique(lookup)) == 69120
    results, keep = {}, []
    for d in [26, 27]:
        data = load(d, folder, shell)
        protected = transverse_guards(data["lifts"], p, b, d)
        exceptional = np.unique(labels[~protected.all(1)])
        assert np.array_equal(protected, np.broadcast_to(
            ~np.isin(labels[:, None], exceptional), protected.shape))
        assert len(exceptional) == 3
        if d == 26:
            common = protected
        else:
            assert np.array_equal(common, protected)
        keep.append(np.isin(lookup, keys(data["mixed"])).reshape(-1, 32))
        src = data["source"]
        src = src[square(src[:, 24:]) == 0, :24]
        available = np.isin(lookup, keys(src)).reshape(-1, 32)
        counts = [int((available & (labels[:, None] == j)).sum()) for j in exceptional]
        assert int((available & protected).sum()) == int(available.sum())-sum(counts)
        results[d] = dict(common_lifts=len(data["lifts"]), common_mixed=int(keep[-1].sum()),
                          protected_sites=int(protected.sum()), source_retained=int(available.sum()),
                          source_exceptional=counts, source_covered=int((available & protected).sum()),
                          min_row_pairs=data["pairs"])
    nums = moments(p, rows, b, keep)
    for k, d in enumerate([26, 27]):
        n = int(nums[:, :, k].min())
        assert n >= 720
        results[d].update(min_opposites=n, further_deletions=n-720)
    return results


if __name__ == "__main__":
    print(json.dumps(check(Path(sys.argv[1])), indent=2))
