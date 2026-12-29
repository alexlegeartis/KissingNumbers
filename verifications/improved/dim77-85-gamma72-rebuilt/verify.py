#!/usr/bin/env python3
"""Check all signed Gamma72 lifts in 77D to 85D from the Leech frame."""
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from itertools import combinations
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "dim73-82-gamma72-depth6-lattice"
DIMS = range(77, 86)
CORE = 6_218_175_600
PREVIOUS = (6223234328, 6226571472, 6232148054, 6243307240, 6234658944,
            6238411492, 6242536524, 6247163912, 6251849384)
WITHDRAWN = (6223377992, 6227143800, 6233438398, 6246118720, 6251562978,
             6269102538, 6278834796, 6292644032, 6297321110)
PAIRS = ((0, 1), (0, 2), (1, 2))
ORDERED = PAIRS + tuple((j, i) for i, j in PAIRS)

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def integers(x, bound):
    assert x.dtype.kind in "iu" and x.size and x.min() >= -bound and x.max() <= bound
    return x.astype(np.int64)


def parent():
    for name, digest in (
        ("verify.py", "35b943ae846ba62a0270f1b3d5ff4f5280c208de4f4c2c5dd5df24ce3bc787df"),
        ("theta.py", "168d5d052ce0a6e62085800a1fa956e88791519349bab7309409dec85420f073"),
    ):
        assert sha256((BASE / name).read_bytes()).hexdigest() == digest
    saved = sys.argv
    try:
        sys.argv = [str(BASE / "verify.py")]
        sys.path.insert(0, str(BASE))
        with redirect_stdout(StringIO()):
            return runpy.run_path(sys.argv[0])
    finally:
        sys.path.pop(0)
        sys.argv = saved


def span(basis):
    rows = np.array([0], dtype=np.int64)
    for x in basis:
        rows = np.r_[rows, rows ^ x]
    assert len(np.unique(rows)) == len(rows)
    return rows


def labels(P, basis, name):
    assert basis.shape == (12,)
    words = span(integers(basis, 2**24-1))
    bits = (words[:, None] >> np.arange(24)) & 1
    assert np.array_equal(bits @ P[name] % 2, bits)
    return words, bits


def check_blocks(P, A, B, table, a, norm):
    # Stored in the orthogonal frame. Recover integral Leech coordinates
    # and verify both labels of every representative before using products.
    J, F = P["J"], P["F"]
    assert table.shape == ((4096, 24) if norm == 6 else (4096, 24, 24))
    idx = np.nonzero(np.any(table.reshape(4096, -1), axis=1))[0]
    v = table[idx]
    if norm == 8:
        assert np.all(v @ v.transpose(0, 2, 1) == 64 * np.eye(24, dtype=int))
    z = v.reshape(-1, 24) @ J
    assert not (z % 8).any()
    z //= 8
    assert np.all(((z @ F)*z).sum(1) == norm)
    assert np.all((z @ P["A"] % 2) @ P["p24"] == A[a])
    assert np.array_equal((z @ P["B"] % 2) @ P["p24"], np.repeat(B[idx], 24 if norm == 8 else 1))
    return idx


def geometry(data):
    P = parent()
    A, left = labels(P, data["a_basis"], "A")
    B, right = labels(P, data["b_basis"], "B")
    K = integers(data["plane"], 4095)
    H = integers(data["subspace"], 4095)
    assert K.shape == (3,) and 0 < K.min() and K[0] ^ K[1] == K[2]
    assert H.shape == (128,) and H.min() == 0
    assert np.array_equal(span(H[1 << np.arange(7)]), H)
    rev = {int(word): i for i, word in enumerate(B)}
    M = np.zeros((4096, 24), dtype=np.int64)
    for i in range(1, 4096):
        M[i] = sorted(rev[v] for v in P["M4"][A[i]])
    O = (left[K] @ P["F"] @ right.T) % 2
    assert not O[:, H].any() and not O[:, M[K]].any()
    # These conditions rule out every raw 4+4 and 4+6 in a mixed phase.
    for a, b in combinations(K, 2):
        assert not np.isin(M[a, :, None] ^ M[b, None, :], H).any()
    six = integers(data["six"], 8)
    eight = integers(data["eight"], 8)
    assert len(six) == len(eight) == 3
    for i, a in enumerate(K):
        u = check_blocks(P, A, B, six[i], a, 6)
        assert np.array_equal(u, np.nonzero(O[i])[0])
        v = check_blocks(P, A, B, eight[i], a, 8)
        used = np.unique(M[np.delete(K, i), :, None] ^ H)
        assert np.array_equal(v, used)
    # A nonzero B-only phase supplies 24 antipodal axes in each block.
    for t in H[1:]:
        raw = np.r_[right[t], np.zeros(48, dtype=np.int64)]
        P["prove"](raw, 4)
        assert P["contact"](raw, 4) == 144
    coords = [np.flatnonzero(O[i] & O[j]) for i, j in PAIRS]
    assert all(len(indices) == 1024 for indices in coords)
    # All admissible offsets perpendicular to the plane. Keep the
    # subspace first to make the earlier 128 entries easy to identify.
    disallowed = np.concatenate([(M[i, :, None] ^ M[j, None, :]).ravel()
                                 for i, j in combinations(K, 2)])
    extra = np.setdiff1d(np.flatnonzero(~O.any(axis=0)), np.r_[disallowed, H])
    offsets = np.r_[H, extra]
    assert len(offsets) == 338
    assert not O[:, offsets].any()
    # The two norm-six blocks give the same nonzero functional on K.
    # Its kernel is the omitted label. It cannot change by a K-labelled root.
    for (p, q), entries in zip(PAIRS, coords, strict=True):
        assert np.all(O[3-p-q, entries] == 0)
    # Integral coordinates in the same orthogonal frame for the Leech roots.
    roots = P["W"]
    la = (roots @ P["A"] % 2) @ P["p24"]
    lb = (roots @ P["B"] % 2) @ P["p24"]
    vectors = roots @ P["F"] @ P["J"].T
    plus = vectors[np.arange(len(vectors)), (vectors != 0).argmax(1)] > 0
    ra = {int(word): i for i, word in enumerate(A)}
    ia = np.array([ra[int(i)] for i in la[plus]])
    ib = np.array([rev[int(i)] for i in lb[plus]])
    order = np.argsort(ia*4096 + ib)
    assert np.array_equal(ia[order], np.repeat(np.arange(1, 4096), 24))
    assert np.array_equal(ib[order], M[1:].ravel())
    X = np.zeros((4096, 24, 24), dtype=np.int16)
    X[1:] = vectors[plus][order].reshape(-1, 24, 24)
    assert np.all((X[1:].astype(np.int64)**2).sum(axis=2) == 32)
    return M, offsets, K, coords, six, eight, X


def triples(M, H, K):
    # For A3=h the other A labels must be h+a and h+b.
    a, b = K[:2]
    phase = np.full(4096, len(H), dtype=np.int64)
    phase[H] = np.arange(len(H))
    chunks = []
    for h in range(1, 4096):
        if h in (a, b):
            continue
        x, y, z = M[a ^ h], M[b ^ h], M[h]
        t = phase[x[:, None, None] ^ y[None, :, None] ^ z[None, None, :]]
        i, j, k = np.nonzero(t < len(H))
        chunks.append(np.column_stack((t[i, j, k], np.full(len(i), h), x[i], y[j], z[k])))
    rows = np.vstack(chunks)
    rows = rows[np.lexsort(rows.T[::-1])]
    assert np.array_equal(rows[:, 0], np.repeat(np.arange(len(H)), 13824))
    return rows[:, 1:]


def equal_pairs(key):
    """Emit every unordered pair sharing a key, sorted by position gap."""
    order = np.argsort(key, kind="stable")
    k = key[order]
    for gap in range(1, len(k)):
        j = np.flatnonzero(k[:-gap] == k[gap:])
        if not len(j):
            break
        yield order[j], order[j+gap]


def triplet_conflicts(rows, count):
    # Distinct phases can disagree in one block only. The common A label
    # makes two different root lines in that block orthogonal.
    edges = []
    for i, j in combinations((1, 2, 3), 2):
        key = (rows[:, 0] << 24) | (rows[:, i] << 12) | rows[:, j]
        for x, y in equal_pairs(key):
            assert (x//13824 < y//13824).all()
            edges.append(np.column_stack((x, y)))
    pairs = np.vstack(edges)
    code = (pairs[:, 0]//13824)*count + pairs[:, 1]//13824
    order = np.argsort(code)
    cuts = np.bincount(code, minlength=count**2).cumsum()[:-1]
    return np.split((pairs[order] % 13824).astype(np.int32), cuts)


def positive(p, q, k):
    """Sign of p + q sqrt(k), with integral arguments."""
    return ((p >= 0) & (q >= 0) & ((p > 0) | (q > 0))
            | (p > 0) & (q < 0) & (p*p > k*q*q)
            | (p < 0) & (q > 0) & (k*q*q > p*p))


def tails(data, d):
    a, b = (integers(data[f"{d}_{s}"], 24) for s in ("a", "b"))
    k = int(integers(data[f"{d}_k"], 3).item())
    w = integers(data[f"{d}_w"], 3)
    assert w.ndim == 1 and a.ndim == 2 and a.shape == b.shape and a.shape[1] == len(w)
    assert len(w) == max(8, d-72)
    assert k in (1, 2, 3) and np.all(w > 0)
    assert k != 1 or not b.any()
    w0 = np.ones_like(w)
    if d == 82:
        assert w.tolist() == [1]*5 + [3]*5 and k == 1
        w0 = 3//w
    else:
        assert (w == 1).all()
    g = (a*w) @ a.T + k*(b*w) @ b.T
    h = (a*w) @ b.T + (b*w) @ a.T
    norm = int(g[0, 0])
    n = len(g)
    assert n % 2 == 0 and norm > 0
    assert (np.diag(g) == norm).all() and not np.diag(h).any()
    assert np.array_equal(a[:n//2], -a[n//2:]) and np.array_equal(b[:n//2], -b[n//2:])
    np.fill_diagonal(g, 0)
    assert not positive(2*g - norm, 2*h, k).any()
    edge = positive(g, h, k)
    # Pure tails are twice the mixed tails. The additional ones are 2*x/|x|.
    x = integers(data[f"{d}_x"], 10)
    p = integers(data[f"{d}_phase"], 127)
    assert x.ndim == 2 and x.shape[1] == len(w) and p.shape == (len(x),) and p.min() > 0
    if d <= 79:
        # The E6 and E7 sections have a common coordinate suffix.
        assert len(w) == 8
        if d == 77:
            assert not x[:, 5:].any() and a.shape[1] == 8 and not a[:, 5:].any()
        else:
            assert (a[:, d-73:] == a[:, -1:]).all() and (x[:, d-73:] == x[:, -1:]).all()
        assert not b.any()
    else:
        assert len(w) == d-72
    z = (x*w0) @ x.T
    q = np.diag(z).copy()
    assert q.min() > 0
    np.fill_diagonal(z, 0)
    assert (z[p[:, None] == p] <= 0).all()
    assert np.all(4*np.maximum(z, 0)**2 <= q[:, None]*q)
    # For 82D the two complementary diagonal scalings multiply to sqrt(3).
    u, v = x @ a.T, x @ b.T
    scale = 3 if d == 82 else 1
    assert abs(u).max() <= 1000 and abs(v).max() <= 1000 and norm <= 144
    assert not positive(2*scale*(u*u + k*v*v) - q[:, None]*norm, 4*scale*u*v, k).any()
    return edge, len(x)


def marked(data, name, n, width):
    x = data[name]
    assert x.dtype == np.uint8 and x.shape == (n, width//8)
    return np.unpackbits(x, axis=1, bitorder="little")


def check_shared(keys, rows, edge, vectors=None, norm=None):
    """Check selected pairs with an identical block by the actual raw distance."""
    order = np.argsort(keys, kind="stable")
    cuts = np.flatnonzero(np.diff(keys[order])) + 1
    bounds = np.r_[0, cuts, len(keys)]
    if vectors is not None:
        # The supplied coordinates are inner products with an orthogonal
        # norm-eight frame. The raw Leech product is the matrix entry / 8.
        assert vectors.shape == (len(keys), 24) and norm in (6, 8)
        v = vectors.astype(np.float32)
        assert not len(v) or 24*int(abs(v).max())**2 < 2**24
    for pos in np.flatnonzero(np.diff(bounds) > 1):
        ids = order[bounds[pos]:bounds[pos+1]]
        t = rows[ids]
        if vectors is None:
            # Distinct norm-four blocks with the same first label and
            # different second labels have dot zero for both signs.
            assert not edge[t[:, None], t].any()
        else:
            right = v[ids]
            for i in range(0, len(t), 256):
                use = slice(i, i+256)
                # raw distance = 2*norm - 2*dot. Reject distance < 12
                # on every positive tail pair, including distance 8.
                too_close = right[use] @ right.T > 8*(norm - 6)
                assert not (too_close & edge[t[use, None], t]).any()


def cross_conflicts(rows, frame):
    # Compare color zero with the left rotation by one block. The third
    # first-label h is arbitrary, so the common block fixes the other h.
    M, offsets, K, _, _, _, X = frame
    count = len(offsets)
    shifts = np.array([K[0], K[1], 0])
    # Map each label to its position in a list of 24 root lines.
    index = np.full((4096, 4096), -1, dtype=np.int8)
    index[np.arange(1, 4096)[:, None], M[1:]] = np.arange(24)
    h = rows[:, 0].astype(np.int32)
    lines = np.stack([index[h ^ int(shifts[k]), rows[:, k+1]] for k in range(3)])
    assert lines.min() >= 0
    target = np.full((4096, 24, 24, 24), -1, dtype=np.int32)
    target[(h, *lines)] = np.arange(len(h), dtype=np.int32)
    # A pair of different roots can differ by a root exactly when the
    # absolute raw Gram entry is 2. Compute this independently of the search.
    options = {}
    for diff in K:
        D = X @ X[np.arange(4096) ^ diff].transpose(0, 2, 1)
        allowed = (abs(D) == 16).reshape(-1, 24)
        options[int(diff)] = (allowed.sum(1, dtype=np.int32),
                              np.nonzero(allowed)[1].astype(np.int8))
    def matches(k, source, dest):
        counts, slots = options[source ^ dest]
        key = (h ^ source)*24 + lines[k]
        return counts[key], (np.cumsum(counts, dtype=np.int32)-counts)[key], slots
    edges = []
    for pivot in range(3):
        delta = int(shifts[pivot] ^ shifts[(pivot+1)%3])
        i, j = (pivot+1)%3, (pivot+2)%3
        both = []
        for k in (i, j):
            x = int(shifts[k])
            y = int(shifts[(k+1)%3]) ^ delta
            both.append(matches(k, x, y))
        (nx, beginx, sx), (ny, beginy, sy) = both
        size = nx * ny
        left = np.repeat(np.arange(len(h), dtype=np.int32), size)
        rank = np.arange(len(left), dtype=np.int32) - (np.cumsum(size, dtype=np.int32)-size)[left]
        dest = [None]*3
        dest[(pivot+1)%3] = lines[pivot, left]
        dest[(i+1)%3] = sx[beginx[left] + rank//ny[left]]
        dest[(j+1)%3] = sy[beginy[left] + rank%ny[left]]
        right = target[(h[left] ^ delta, *dest)]
        keep = right >= 0
        edges.append(np.column_stack((left[keep], right[keep])))
    pairs = np.vstack(edges)
    code = (pairs[:, 0]//13824)*count + pairs[:, 1]//13824
    assert not ((pairs[:, 0]//13824 < 128) & (pairs[:, 1]//13824 < 128)).any()
    cuts = np.bincount(code, minlength=count**2).cumsum()[:-1]
    return np.split((pairs[np.argsort(code)] % 13824).astype(np.int32), cuts)


def assignment(data, d, edge, frame, links):
    M, H, K, coords, six, eight, _ = frame
    same, cross, special = links
    count = len(H)
    n = len(edge)
    label = integers(data[f"{d}_address"], count*3 - 1)
    assert label.shape == (n,) and label.min() >= 0
    triple = marked(data, f"{d}_triple", n, 13824)
    double = marked(data, f"{d}_double", n, 3*1024*4)
    mixed = marked(data, f"{d}_mixed", n, 6*24*24*2)
    # Distinct nonopposite tails cannot share any identical horizontal point.
    for u, v in equal_pairs(label):
        check = abs(u-v) != n//2
        for mask in (triple, double, mixed):
            assert not (mask[u[check]] & mask[v[check]]).any()

    color, phase = divmod(label, count)
    extra = phase >= 128
    assert not mixed[extra].any()
    assert not (triple[extra] & special[phase[extra]]).any()
    i, j = np.nonzero(edge & ((color[:, None]+1) % 3 == color))
    for x, y in zip(i, j, strict=True):
        pairs = cross[phase[x]*count + phase[y]]
        if len(pairs):
            assert not (triple[x, pairs[:, 0]] & triple[y, pairs[:, 1]]).any()
    i, j = np.nonzero(edge & (color[:, None] == color) & (phase[:, None] < phase))
    for x, y in zip(i, j, strict=True):
        pairs = same[phase[x]*count + phase[y]]
        assert not (triple[x, pairs[:, 0]] & triple[y, pairs[:, 1]]).any()
    for c in range(3):
        part = np.flatnonzero(color == c)
        for k, (p, q) in enumerate(PAIRS):
            ti, pos = np.nonzero(double[part, k*4096:(k+1)*4096])
            row = part[ti]
            l = coords[k][pos//4]
            r = l ^ H[phase[row]]
            s, t = pos & 1, (pos >> 1) & 1
            right = six[q, r] * (1-2*t[:, None])
            left = six[p, l] * (1-2*s[:, None])
            check_shared(2*l+s, row, edge, right, 6)
            check_shared(2*r+t, row, edge, left, 6)
        for k, (p, q) in enumerate(ORDERED):
            ti, pos = np.nonzero(mixed[part, k*1152:(k+1)*1152])
            row = part[ti]
            l = M[K[p], pos//48]
            r = l ^ H[phase[row]]
            z = (pos % 48)//2
            sign = pos & 1
            right = eight[q, r, z] * (1-2*sign[:, None])
            # Both signs of the norm-four vector are included.
            check_shared(l, row, edge, right, 8)
            check_shared(48*r+2*z+sign, row, edge)
    return 8*int(triple.sum()), int(double.sum()), 2*int(mixed.sum())


def replay():
    results = []
    with np.load(HERE / "witness.npz", allow_pickle=False) as data:
        frame = geometry(data)
        points = triples(*frame[:3])
        same = triplet_conflicts(points, len(frame[1]))
        cross = cross_conflicts(points, frame)
        special = (points[:, 0] == frame[2][2]).reshape(-1, 13824)
        links = same, cross, special
        for d, old, withdrawn in zip(DIMS, PREVIOUS, WITHDRAWN, strict=True):
            edge, extra = tails(data, d)
            t, u, v = assignment(data, d, edge, frame, links)
            total = CORE + t + u + v + len(edge) + 144*extra
            assert total > old
            results.append(dict(dimension=d, comparison=old, withdrawn=withdrawn,
                                triple=t, six_six=u, four_eight=v, pure=len(edge),
                                extra=144*extra, lower_bound=total, gain=total-old))
            print(f"{d}D  {total:,}  (+{total-old:,})  4+4+4 {t:,}  6+6 {u:,}  4+8 {v:,}", flush=True)
    return results


if __name__ == "__main__":
    rows = replay()
    assert rows == json.loads((HERE / "claims.json").read_text())
    print("PASS. Inherited Gamma72 minimum 8 and 6,218,175,600 shortest vectors.")
