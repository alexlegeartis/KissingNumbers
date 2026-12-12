"""Exclude arbitrary projections onto non-contact Leech chords in 26D and 27D."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from segments import ERROR, SCALE, inputs, keys, midpoint, rounded

# Lower bounds on the nearer endpoint's coefficient, in hundredths,
# for the 26D ray check. The interval calculation verifies each bound.
LOW = {-128: 91, -64: 87, -32: 84, 0: 79, 32: 69}


def shell_products(shell, cuda):
    """Check all Leech products, including the gap between 32 and 64."""
    if cuda:
        import cupy as xp
    else:
        xp = np
    y = xp.asarray(shell, dtype=xp.float32)
    batch = 2048 if cuda else 128
    for start in range(0, len(shell), batch):
        gram = (y[start:start+batch] @ y[start:].T).astype(xp.int16)
        assert not bool(xp.any(((gram & 31) != 0) | (xp.abs(gram) == 96)))


def frames(x, k):
    """The poles are signed pairs. Each signed axial tail carries a basis and its negatives."""
    for tail in product((-8, 0, 8), repeat=k):
        w = sum(t != 0 for t in tail)
        rows = x[(x[:, 24:] == tail).all(1), :24]
        if w == 2:
            assert len(rows) == 1 and not rows.any()
        if w == 1:
            assert len(rows) == 48
            assert np.isin(keys(-rows), keys(rows)).all()
            assert np.array_equal(rows.T @ rows, 128*np.eye(24))


def intervals(k):
    """Integer interval proof on (lambda, M), where M is the largest absolute tail entry."""
    # The body is lambda*u+(1-lambda)*v and the squared tail length is q.
    # All lengths below are in units 1/h and squared lengths in units 1/h^2.
    h = 2048
    m = np.arange(8*h, dtype=np.int64)
    for dot, lower in LOW.items():
        # If z=2*body_of_lift-u is a shell point, z.v >= -64 unless
        # z=-v. The latter requires dot=-64. Cauchy and the explicit
        # antipodal case also give a bound for dot=-128.
        base = -96 if dot in (-128, -64) else (dot-64)//2
        for a in range(h//2, h):
            q0 = 2*(a+1)*(h-a-1)*(128-dot)
            q1 = 2*a*(h-a)*(128-dot)
            # M is in [m/h,(m+1)/h]. The poles bound the other entries
            # by min(M,8-M). The axial frames give 128-q <= 24*(8-M)^2.
            live = (m*m <= q1) & (q0 <= (m+1)**2+(k-1)*np.minimum(m+1, 8*h-m)**2)
            live &= 128*h*h-q1 <= 24*(8*h-m)**2
            if not live.any():
                continue
            assert 128*a+(h-a)*dot > 64*h
            if k == 2:
                assert a*100 >= h*lower and q1 <= 41*h*h
            # For a sign-aligned lift only two coordinates contribute.
            # Their l1 norm is >= their l2 norm and >= their squared
            # l2 norm divided by M. Apply both bounds simultaneously.
            need = 64*h - (96*a+base*(h-a))
            if need >= 0:
                hi = m[live]+1
                sq = q0-(k-2)*hi*hi
                assert np.all((16*sq > need*need) | (4*sq > need*hi))


def guard_bound(u, guards, shell):
    """Use a positive sum of nearby rays as a separating functional."""
    if not len(guards):
        return False
    r = guards.sum(axis=0)
    head = r[:24]
    c = int(head @ u)
    rhs = len(guards)*(64*SCALE+ERROR)
    if c <= rhs:
        return False
    # q <= 41 and the coefficient of u is at least LOW[dot]/100.
    # The right endpoint lambda=1 has already passed the strict check.
    dots = shell.astype('f') @ u.astype('f')
    values = shell @ head
    for dot, lower in LOW.items():
        v = int(values[dots == dot].min())
        gap = lower*c + (100-lower)*v - 100*rhs
        if gap <= 0 or gap*gap <= 10000*41*int(r[24:] @ r[24:]):
            return False
    return True


def endpoint_check(deleted, common, switches, shell):
    k = common[0].shape[1]-24
    signs = np.array(list(product((-1, 1), repeat=k)), dtype=np.int16)
    universe = set(keys(shell).tolist())
    groups = [common, *(side for pair in switches for side in pair)]
    witnesses = [[] for _ in deleted]
    for g, (rows, rays) in enumerate(groups):
        # A retained u works by itself. A midpoint lift based at u works
        # whenever its nonzero tail signs agree with the new point.
        rows = rows[np.isin((rows[:, 24:]**2).sum(1), [0, 32])]
        if g == 0:
            rows = rows[rows[:, 24:].any(1)]
        rhs = rows[:, :24].astype('f').T
        for start in range(0, len(deleted), 256):
            prod = deleted[start:start+256].astype('f') @ rhs
            i, j = np.nonzero(prod >= 96)
            for u, t in zip(start+i, j):
                row = rows[t]
                if not row[24:].any():
                    if np.array_equal(row[:24], deleted[u]):
                        witnesses[u].append((g, np.ones(len(signs), bool), None))
                    continue
                z = 2*row[:24]-deleted[u]
                if keys(z[None])[0].tobytes() in universe:
                    assert int(row[:24] @ deleted[u]) == 96
                    witnesses[u].append((g, signs @ row[24:] == 8, None))
        z = rounded(rays)
        for i, j in zip(*np.where(deleted @ z[:, :24].T > 100*SCALE)):
            witnesses[i].append((g, np.zeros(len(signs), bool), z[j]))
    used = 0
    for u, candidates in zip(deleted, witnesses):
        relevant = sorted({(g-1)//2 for g, _, _ in candidates if g})
        for mask in product((0, 1), repeat=len(relevant)):
            active = {0, *(1+2*j+bit for j, bit in zip(relevant, mask))}
            have = np.zeros(len(signs), dtype=bool)
            near = []
            for g, cover, ray in candidates:
                if g in active:
                    have |= cover
                    if ray is not None:
                        near.append(ray)
            if not have.all():
                assert k == 2 and guard_bound(u, np.array(near), shell)
                used += 1
    return used


def check(d, folder, shell):
    deleted, common, switches = inputs(d, folder)
    frames(common[0], d-24)
    intervals(d-24)
    used = endpoint_check(deleted, common, switches, shell)
    return dict(dimension=d, switches=len(switches), endpoints=len(deleted),
                local_guard_tests=used)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="*", type=int, choices=(26, 27))
    parser.add_argument("--data", type=Path, default=Path("."))
    parser.add_argument("--cuda", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use a Python interpreter with assertions enabled")
    shell = 2*midpoint.build().astype(np.int16)
    shell_products(shell, args.cuda)
    print(json.dumps([check(d, args.data, shell) for d in args.dimensions or [26, 27]],
                     indent=2))
