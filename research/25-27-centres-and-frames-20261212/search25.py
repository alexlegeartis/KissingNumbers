"""Numerically rotate all 971 triples during an exchange of split centres."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from centres import SOURCE, exact

RADIUS = math.sqrt(12)


def normalize(rows):
    return rows * np.sqrt(32 / np.sum(rows**2, axis=1))[:, None]


def initial(source, keep_all):
    raw = source.read_bytes()
    if sha256(raw).hexdigest() != SOURCE:
        raise ValueError("Expected the pinned version 0.3 exact.json")
    cert = json.loads(raw)
    shell, _ = exact.independent_shell()
    co, den, removed, labels, _, twice, groups = exact.reconstruct(cert, set(shell))
    z = np.einsum("ijk,j->ik", np.array(co, float), np.sqrt([1, 2, 3, 6]))
    z /= np.array(den, float)[:, None]
    shifts = np.array([group["shift"] for group in cert["classes"]])
    owners = np.array(cert["local_owners"])
    mate = owners[24].copy()
    mate[shifts[2] != 0] *= -1
    assert tuple(mate) not in removed and tuple(mate) in set(shell)
    removed.add(tuple(mate))
    active = np.ones(len(owners), bool)
    if not keep_all:
        active[32] = False
        removed.remove(tuple(owners[32]))
    bulk = np.array(sorted(set(shell)-removed), float)
    mid = np.repeat(twice / 2, 3, axis=0)
    direction = shifts[labels] / 2
    circles = z[:len(labels)]
    angle = np.arctan2(circles[:, 24] / RADIUS,
                       np.sum((circles[:, :24]-mid)*direction, axis=1) / 12)
    extras = z[len(labels):]
    scores = extras[:, :24] @ owners.T
    nearest = np.where(scores.max(1) > 20, scores.argmax(1), -1)
    pairs = [extras[nearest == k] for k in np.flatnonzero(active)]
    assert all(len(p) == 2 for p in pairs)
    new = np.c_[np.tile(mate*math.sqrt(.75), (2, 1)), [math.sqrt(8), -math.sqrt(8)]]
    rows = np.vstack([*pairs, new, extras[nearest < 0]])
    layout = (mid, direction, labels, bulk)
    owners = np.vstack([owners[active], mate])
    return cert["classes"], owners, rows, angle*RADIUS, layout


def positions(t, mid, direction):
    angle = t / RADIUS
    return np.c_[mid + direction*np.cos(angle)[:, None], RADIUS*np.sin(angle)]


def step(rows, t, layout, margin, radius, iterations, slack):
    """Update a small set of near pairs, then rebuild it on the next step."""
    mid, direction, labels, bulk = layout
    n = len(rows)
    circles = positions(t, mid, direction)
    c = circles.astype("f")
    i, j = np.where(np.triu(c @ c.T > 16-margin, 1))
    use = (labels[i] != labels[j]) | (i//3 == j//3)
    p, q = np.where(np.triu(rows @ rows.T > 16-margin, 1))
    a, b = np.where(rows @ circles.T > 16-margin)
    left = np.r_[p, a, i[use]+n]
    right = np.r_[q, b+n, j[use]+n]
    u, v = np.where(rows[:, :24].astype("f") @ bulk.T.astype("f") > 16-.72*margin)
    shell = bulk[v]
    dot = lambda x, y: np.einsum("ij,ij->i", x, y)

    def loss(w):
        raw = w[:25*n].reshape(-1, 25)
        free = normalize(raw)
        s = w[25*n:]
        current = positions(s, mid, direction)
        x = np.vstack([free, current])
        grad = np.zeros_like(x)
        excess = (dot(x[left], x[right]) - 16 + slack).clip(min=0)
        e = excess > 0
        np.add.at(grad, left[e], excess[e, None]*x[right[e]])
        np.add.at(grad, right[e], excess[e, None]*x[left[e]])
        outer = (dot(free[u, :24], shell) - 16 + slack).clip(min=0)
        f = outer > 0
        np.add.at(grad[:, :24], u[f], outer[f, None]*shell[f])
        # A soft trust region limits excursions beyond the current set of pairs.
        delta = free-rows
        distance = np.sqrt(dot(delta, delta))
        jump = (distance-radius).clip(min=0)
        grad[:n] += delta * (20*jump / np.maximum(distance, 1e-12))[:, None]
        g = grad[:n] - free*(dot(grad[:n], free)/32)[:, None]
        g *= np.sqrt(32 / dot(raw, raw))[:, None]
        ds = s-t
        over = ds-ds.clip(-radius, radius)
        tangent = np.c_[-direction*(np.sin(s/RADIUS)/RADIUS)[:, None], np.cos(s/RADIUS)]
        gt = dot(grad[n:], tangent) + 20*over
        value = (excess@excess + outer@outer + 20*(jump@jump + over@over))/2
        return value, np.r_[g.ravel(), gt]

    result = minimize(loss, np.r_[rows.ravel(), t], method="L-BFGS-B", jac=True,
                      options=dict(maxiter=iterations, ftol=1e-22, gtol=1e-13, maxcor=18))
    return normalize(result.x[:25*n].reshape(-1, 25)), result.x[25*n:], result.fun


def rational(row):
    # Intersect a rational secant through a rational point with the sphere.
    base = np.array([4, 4]+[0]*23, dtype=object)
    if row[:2].sum() > 0:
        base = -base
    v = np.array([round(float(x-b)*10**12) for x, b in zip(row, base)], dtype=object)
    den = v @ v
    num = den*base - 2*(base @ v)*v
    gcd = math.gcd(den, *num)
    return dict(numerator=(num//gcd).tolist(), denominator=den//gcd)


def save(path, classes, owners, rows, t, layout):
    # Rotate relative to the algebraic base phases used by the exact verifier.
    base = np.zeros((len(t)//3, 3))
    base[layout[2][::3] == 0, 0] = math.asin((3-math.sqrt(6))/6)
    base[:, 1:] = np.array([1, -1])*math.acos(-1/math.sqrt(3))
    den = 10**13
    p = np.rint(den*np.tan((t/RADIUS-base.ravel())/2)).astype(np.int64)
    data = dict(points=len(layout[-1])+len(rows)+len(t), classes=classes,
                rotation_half_tangent_denominator=den, rotation_half_tangent_numerators=p.tolist(),
                local_owners=owners.tolist(), small=[rational(row) for row in rows])
    with path.open("x") as stream:
        json.dump(data, stream, separators=(",", ":"))
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path, help="New candidate file, subject to exact verification")
    parser.add_argument("--keep-all", action="store_true", help="Target 197596 by splitting all 60")
    args = parser.parse_args()
    classes, owners, rows, t, layout = initial(args.source, args.keep_all)
    radii = [.57, .4, .32, .21, .15, .115, .09, .07, .05, .04, .025]
    margins = [1.6, 1.15, .85, .58, .44, .28, .2, .125, .09, .07, .045]
    iterations = [55, 75, 105, 145, 180, 240, 290, 360, 540, 700, 780]
    for k in range(23):
        i = min(k, 10)
        rows, t, val = step(rows, t, layout, margins[i], radii[i], iterations[i], 1e-6)
        print(f"Step {k+1}   loss {val:.8g}", flush=True)
        if k >= 6 and val < 1e-18:
            break
    if val >= 1e-18:
        raise SystemExit("Unresolved conflicts. No candidate written.")
    for slack in (1e-5, 1e-4, 5e-4):
        for _ in range(5):
            rows, t, val = step(rows, t, layout, .08, .027, 1600, slack)
            if val < 1e-18:
                break
        if val >= 1e-18:
            raise SystemExit("Margin target missed. No candidate written.")
    save(args.output, classes, owners, rows, t, layout)
    print("Candidate written. Run the exact verifier before using it.")
