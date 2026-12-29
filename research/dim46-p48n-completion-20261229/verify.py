"""Sharp completion bound under the P48n family inequalities in 46D."""

from pathlib import Path
from runpy import run_path
import sys
from math import isqrt
import numpy as np

from polytope import require, vertices


BASE = Path(__file__).resolve().parents[2] / "verifications/improved/dim41-46-p48-heads"
DATA = BASE / "data"
G = dict(np.load(DATA / "e8_geometry.npz"))
model = dict(np.load(DATA / "candidate_46.npz"))
tiny = np.load(DATA / "population_table.npz")["tiny"].astype(np.int64)
digits, powers, mu = (G[k].astype(np.int64) for k in ("digits", "powers", "mu"))
C, R, H, W, poles = (model[k].astype(np.int64) for k in
                     ("classes", "r3", "head_numerators", "weights", "pure_directions"))
norm = 576*R + (H*H).sum(1)
fixed = (R >= 14) & (norm == 18*576)
central = 199
# A vector h in the head space is E @ u for six free coordinates u.
E = np.eye(6, dtype=np.int64)[[0, 1, 2, 2, 3, 4, 5, 0]]
E[-1] = [1, 1, 0, 1, 1, 1]
simple = np.array([[-2, 2, 0, 0, 0, 0, 0, 0], [0, -2, 0, 0, 2, 0, 0, 0],
                   [0, 0, 0, 0, -2, 2, 0, 0], [0, 0, 0, 0, 0, -2, 2, 0],
                   [0, 0, 2, 2, 0, 0, 0, 0], [1, 1, -1, -1, 1, -1, -1, 1]])
normal = np.array([[0, 0, -2, 2, 0, 0, 0, 0], [-1, -1, -1, 1, -1, -1, -1, 1]])


def distance(i, j):
    return mu[((digits[i]-digits[j]) % 3) @ powers] // 4


def reflections():
    """Prove that the reductions preserve the inequalities, without assuming group orders."""
    require(np.array_equal(digits @ powers, np.arange(6561)) and (mu % 4 == 0).all(),
            "residues")
    require((normal @ E == 0).all() and (H @ normal.T == 0).all()
            and (poles @ normal.T == 0).all(), "head space")
    require(np.array_equal(tiny > 0, mu == 32) and tiny.sum() == 30240, "short classes")
    families = set(zip(C, R, map(tuple, H)))
    maps = []
    for v in np.vstack([simple, normal]):
        require(v @ v == 8, "reflector")
        match, = np.flatnonzero((G["u"] == v).all(1))
        root = digits[G["ids"][match]]
        coeff = digits @ G["A"].astype(np.int64) @ v
        require((coeff % 4 == 0).all() and (H @ v % 4 == 0).all(), "integral reflection")
        perm = ((digits - (coeff//4)[:, None]*root) % 3) @ powers
        require(np.array_equal(perm[perm], np.arange(6561)) and perm[central] == central
                and np.array_equal(mu[perm], mu), "class isometry")
        reflected = H - ((H @ v)//4)[:, None]*v
        require(set(zip(perm[C], R, map(tuple, reflected))) == families, "head action")
        maps.append(perm)
    return np.array(maps)


def region(c, r, rhs=216, extra=(), negative=False, roots_only=False):
    """Cut by fixed families. rhs bounds 24 times half the product of lengths."""
    ids = np.where(R == 16)[0] if roots_only else np.where(fixed & (R < 18))[0]
    twice = r + R[ids] - 18 + distance(c, C[ids])
    if negative:
        ids = ids[twice == 14]
        twice = np.full(len(ids), 14)
    rows = np.column_stack([H[ids] @ E, 12*twice-rhs])
    if len(extra):
        rows = np.vstack([rows, np.column_stack([np.array(extra) @ E,
                                                np.zeros(len(extra), dtype=np.int64)])])
    return expand(rows[np.argsort(-rows[:, -1], kind="stable")])


def expand(rows):
    v = vertices(rows)
    a, d = v[:, :6] @ E.T, v[:, 6]
    require(int(np.abs(a).max()) <= 5000 and int(d.max()) <= 1000, "vertex range")
    return a, d, (a*a).sum(1)


def separated(x, y, r, twice=0, floor10=0):
    """Rule out two copies on one body. Use a lower bound on the sum of norms."""
    a, d, n = x
    b, e, m = y
    u = n[:, None]*(e*e) + (d*d)[:, None]*m
    v = (a @ b.T)*d[:, None]*e
    lhs = 10*((2+twice)*u - 8*v)
    rhs = (40*r+floor10*twice)*(d*d)[:, None]*(e*e)
    require((lhs < rhs).all(), "two copies in one region")


def check_pair(c, r, cut=()):
    """Use a smaller polytope when at least one of the norms is small."""
    # Endpoints are ten times the allowed squared head norm.
    grid, factor = {
        22: ([0, 55, 60, 65, 70, 75, 80], 5),
        25: ([0, 35, 45, 55, 65, 75, 80], 10),
    }[c]
    pieces = []
    for lo, hi in zip(grid, grid[1:]):
        q = 144*18*(10*r+hi)
        upper = isqrt(q//10)
        upper += int(10*upper**2 < q)
        require(10*upper**2 >= q, "rounding")
        x = region(c, r, upper, cut)
        pieces.append((lo, x))
        for low, y in pieces:
            separated(x, y, r, factor if low else 0, lo+low)


def root_side():
    c, r = 22, 10
    u, = H[(C == c) & (R == r) & (norm == 12*576)]
    check_pair(c, r, [-u])
    # On the opposite side the q=7 cuts alone pin the head to -2u/24.
    a, d, n = region(c, r, extra=[u], negative=True)
    require((n <= 8*d*d).all() and (n == 8*d*d).sum() == 1, "negative side")
    require((24*a[n == 8*d*d] == -2*u*d[n == 8*d*d, None]).all(), "negative vertex")
    return 2


def two_sides():
    c, r = 14, 10
    u, v = H[(C == c) & (R == r)]
    # For 8 <= m <= 9 the side (u+v).h <= 0 cannot attain 4m-28.
    for lo, hi in [(192, 198), (198, 204), (204, 216)]:
        _, d, n = region(c, r, hi, [u+v])
        require((24*n < (4*lo-24*28)*d*d).all(), "wrong side of sum")
    for direction in (u-v, v-u):
        x = region(c, r, extra=[-u-v, direction])
        separated(x, x, r)
    return 2


def bound(c, r):
    z = int(distance(c, central))
    if r+z > 18:
        return 0
    if r == 18:
        require(c == central and z == 0, "central body")
        return 1
    if (r, c) == (10, 22):
        return root_side()
    if (r, c) == (10, 14):
        return two_sides()
    if (r, c) == (10, 25):
        check_pair(c, r)
        return 1
    x = region(c, r)
    a, d, n = x
    if r+z == 18:
        # The central constraint requires norm exactly 18-r.
        require((n <= (18-r)*d*d).all(), "vertex cap")
        at = n == (18-r)*d*d
        old = H[(C == c) & (R == r)]
        require(len(old) == at.sum() and
                all(((old*k == 24*b).all(1)).any() for b, k in zip(a[at], d[at])),
                "pinned directions")
        return int(at.sum())
    if (r, c) == (12, 38):
        require((n <= 3*d*d).all() and 198**2 >= 144*18*(r+3), "refinement")
        _, d, n = region(c, r, 198)
        require((18*(r*d*d+n) < (r+z)**2*d*d).all(), "central exclusion")
        return 0
    if (r, c) == (12, 199):
        require((2*n <= 9*d*d).all() and 2*207**2 >= 144*18*33, "central refinement")
        x = region(c, r, 207)
    separated(x, x, r)
    return 1


def rank_mod(values):
    """Lower bound on real rank by elimination over a prime field."""
    a = values % 101
    rank = 0
    for j in range(a.shape[1]):
        pivots = np.flatnonzero(a[rank:, j])
        if not len(pivots):
            continue
        i = rank + pivots[0]
        a[[rank, i]] = a[[i, rank]]
        row = a[rank] * pow(int(a[rank, j]), -1, 101) % 101
        a[rank+1:] = (a[rank+1:] - a[rank+1:, j:j+1]*row) % 101
        rank += 1
    return rank


def rigidity():
    """The occupied 16-shell classes force the Gram matrix up to isometry."""
    ids = np.where(R == 16)[0]
    c, h = C[ids], H[ids]
    require(len(set(zip(R[fixed], C[fixed]))) == 343 and len(c) == 72, "core labels")
    require((distance(c, central) == 2).all() and ((h @ h.T).diagonal() == 1152).all(),
            "root lengths")
    tight = distance(c[:, None], c) == 6
    triples = np.array([(i, j, k) for i in range(72) for j in range(i)
                        if tight[i, j] for k in range(j) if tight[i, k] and tight[j, k]])
    a = np.zeros((len(triples), 72), dtype=np.int64)
    a[np.arange(len(triples))[:, None], triples] = 1
    require(len(triples) == 240 and (a @ h == 0).all() and rank_mod(a) == 66, "triangles")
    u = h[:, [0, 1, 2, 4, 5, 6]]
    products = np.column_stack([u[:, i]*u[:, j] for i in range(6) for j in range(i+1)])
    require(rank_mod(u) == 6 and rank_mod(products) == 21, "quadratic forms")
    # Only the 72 root constraints enter this calculation.
    a, d, _ = region(4, 14, roots_only=True)
    old, = H[(R == 14) & (C == 4)]
    require(len(d) == 1 and (24*a[0] == d[0]*old).all(), "forced 14-shell position")
    print("343 occupied classes fix the core up to an orthogonal transformation.")


def all_classes(maps):
    allowed = {18: (0, 24), 16: (8, 32), 14: (16,), 12: (24,), 10: (32,)}
    for r, labels in allowed.items():
        seen = set()
        copies = np.bincount(C[R == r], minlength=len(mu))
        for c in np.flatnonzero(np.isin(mu, labels)):
            if c in seen:
                continue
            orbit = {int(c)}
            while True:
                more = set(maps[:, list(orbit)].ravel()) - orbit
                if not more:
                    break
                orbit.update(more)
            limit = bound(int(c), r)
            require((copies[list(orbit)] == limit).all(), "class multiplicities")
            if (r, c) == (14, 4):
                require(len(orbit) == 270 and set(C[fixed & (R == 14)]) == orbit, "14-shell orbit")
            if (r, c) in ((10, 22), (10, 17)):
                require(len(orbit) == 72, "special orbit")
            print(f"r={r:2}  representative {c:4}  {len(orbit):4} classes  limit {limit}")
            seen.update(orbit)
        require(not copies[list(set(range(len(mu))) - seen)].any(), "unlisted class")


def pure():
    special = (R == 10) & (norm == 18*576)
    x = H[special]
    require(len(set(map(tuple, x))) == 504 and min(W[special]) >= 9, "essential heads")
    require(set(distance(C[special], central)) == {2, 8}, "essential types")
    require((simple @ (1 << np.arange(8)) > 0).all(), "chamber orientation")
    # Every reflection used here permutes X and the poles.
    for a in simple:
        for y in (x, poles):
            require((y @ a % 4 == 0).all() and
                    set(map(tuple, y - ((y @ a)//4)[:, None]*a)) == set(map(tuple, y)),
                    "chamber action")
    dom = x[(x @ simple.T >= 0).all(1)]
    pole, = poles[(poles @ simple.T >= 0).all(1)]
    require(len(dom) == 2 and pole @ pole == 48 and 4*51**2 >= 18*576, "dominant cuts")
    cuts = np.column_stack([np.vstack([-simple, dom, pole]) @ E, [0]*6 + [-51, -51, -6]])
    _, d, n = expand(cuts)
    require((576*n <= 557*d*d).all() and (576*n == 557*d*d).any(), "cap cover")
    print("Pure heads outside the 27 caps require a loss among 504 essential heads.")


def relabeling():
    """The multiplicity ceiling has the same weight after any linear class isometry."""
    neg = (-digits % 3) @ powers
    ids = np.flatnonzero((mu == 32) & (np.arange(len(mu)) < neg))
    require(len(ids) == 960 and np.array_equal(tiny[neg], tiny)
            and min(tiny[ids]) >= 6, "paired populations")
    a = np.zeros((960, 960), dtype=np.int64)
    for other in (ids, neg[ids]):
        a += distance(ids[:, None], other) == 2
    require(np.array_equal(a, a.T), "symmetric adjacency")
    t = tiny[ids]
    t = 960*t - t.sum()
    coeff = np.zeros(len(mu), dtype=np.int64)
    np.add.at(coeff, C[R == 10], 1)
    np.add.at(coeff, C[R == 16], -40)
    v = coeff[ids] + coeff[neg[ids]]
    v = 960*v - v.sum()
    require(np.array_equal(a @ t, -12*t), "population eigenspace")
    require(np.array_equal(a @ (a @ v), 24*(a @ v)), "multiplicity annihilator")
    print("The 13,387,770 body ceiling survives simultaneous linear class isometries.")


def main():
    require(__debug__, "use Python without -O for the inherited verifier")
    require(int(model["head_denominator"]) == 24 and (norm <= 18*576).all(), "scale")
    sys.path.insert(0, str(BASE))
    old = run_path(str(BASE / "verify.py"))
    sys.path.pop(0)
    record = dict(dimension=46, candidate="data/candidate_46.npz", total=13387797)
    old["verify_current"](record, G, tiny)
    require(fixed.sum() == 343 and W[fixed].sum() == 11886750, "fixed set")
    require(np.array_equal(C[R == 18], [central]), "central class")
    rigidity()
    all_classes(reflections())
    pure()
    relabeling()
    require(W.sum() == 13387770 and len(poles) == 27, "total")
    print("PASS  11,886,750 in the core + 1,501,047 outside = 13,387,797 under the family bounds")


if __name__ == "__main__":
    main()
