"""Reproduce the 45D configuration with eleven additional orthogonal lines."""
import argparse
import ctypes
import importlib.util
import json
import subprocess
import tempfile
from itertools import combinations
from math import isqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "dim45-nine-movable-groups"
spec = importlib.util.spec_from_file_location("nine", PARENT / "verify.py")
nine = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nine)
N, P, Q = nine.N, nine.P, nine.Q
UNIT, D = nine.UNIT, nine.D
ptr = nine.ptr
HIGH = 2302  # angular displacement in units of 10^-5 radians
OLD = 7_672_846
YU = 7_672_849
TOTAL = OLD + 22


def check_metric(g):
    # Fraction-free elimination. Positive leading minors suffice.
    assert g.shape == (44, 44) and np.array_equal(g, g.T)
    assert np.abs(g).max() <= 100 and UNIT == 8748
    m, previous = g.astype(object), 1
    for _ in range(44):
        pivot = m[0, 0]
        assert pivot > 0
        m = pivot*m[1:, 1:] - m[1:, 0, None]*m[0, 1:]
        assert not (m % previous).any()
        m //= previous
        previous = pivot


def directions(g):
    # The first ten vectors are given in units of 162 in the section basis.
    rows = [list(map(int, row.split())) for row in (HERE / "lines.txt").read_text().splitlines()]
    assert len(rows) == 10 and all(len(row) == 44 for row in rows)
    assert all(abs(z) <= 40 for row in rows for z in row)
    body = 162 * np.array(rows, dtype=np.int64)
    with np.load(nine.old.SEC / "section.npz") as data:
        assert (body % 324 == data["residues"][63]).all()
    assert np.array_equal(body @ g @ body.T, 36 * UNIT * np.eye(10, dtype=np.int64))
    rays = np.zeros((22, 48), np.int16)
    rays[0, 44], rays[1, 44] = 6, -6
    rays[2:12, :44], rays[12:, :44] = body, -body
    return rays


def small_groups(args, g, families, tasks):
    # The nine-group replay needs no explicit rows for these fixed groups.
    # Here we need them for the comparisons with the eleven lines.
    jobs, heights = {}, {}
    for j in (1, 8, 9):
        for i, radius, z in families[j]:
            key = 10000 + 100*i + radius
            jobs[key] = tasks[key]
            heights[key] = (j, z)
    groups = {j: [] for j in (1, 8, 9)}
    for key, body in nine.old.shells(45, g, 324, UNIT, jobs, args):
        j, z = heights[key]
        block = np.zeros((len(body), 48), np.int16)
        block[:, :44] = body
        block[:, 44] = z
        groups[j].append(block)
    result = {j: np.vstack(blocks) for j, blocks in groups.items()}
    assert [len(result[j]) for j in (1, 8, 9)] == [1161, 256, 216]
    return result


def audit_anchors(g, radii, families, tasks, peaks, spans, x, small, folder):
    # Check every original pair without using a minimum or a shell count
    # to infer an upper bound on the product of two distinct anchors.
    blocks = []
    for j in families:
        rows = small[j] if j in small else x[slice(*spans[j])]
        start = 0
        for i, radius, z in families[j]:
            size = tasks[10000 + 100*i + radius][2]
            block = rows[start:start+size]
            assert len(block) == size and (block[:, 44] == z).all()
            blocks.append((j, block))
            start += size
        assert start == len(rows)
    # Smaller families first reduces the total length of the threshold vectors.
    blocks.sort(key=lambda pair: len(pair[1]))
    assert len(blocks) == 70 and sum(len(block) for _, block in blocks) == OLD
    forms = np.zeros((OLD, 48), np.int8)
    start = 0
    for j, block in blocks:
        for i in range(0, len(block), 32768):
            a = block[i:i+32768].astype(np.int32)
            assert np.abs(a).max() <= 8000 and not a[:, 45:].any()
            b = a.copy()
            b[:, :44] = a[:, :44] @ g.astype(np.int32)
            b[:, 44] *= UNIT
            assert np.all((a.astype(np.int64)*b).sum(1) == UNIT*radii[j])
            assert not (b % 324).any() and np.abs(b // 324).max() <= 127
            forms[start:start+len(a)] = b // 324
            start += len(a)
    with (folder / "anchors.bin").open("wb") as stream:
        forms.tofile(stream)
        end = 0
        for k, (j, block) in enumerate(blocks):
            end += len(block)
            np.array([len(block)], np.int32).tofile(stream)
            # If x = o + 324 b, then f.x <= 27 p iff f.b <= (27 p - f.o)/324.
            origin = block[0].astype(np.int32)
            cuts = -(forms[:end] @ origin)
            start = 0
            for i, earlier in blocks[:k+1]:
                cuts[start:start+len(earlier)] += 27*peaks[i, j]
                start += len(earlier)
            assert start == end and not (cuts % 324).any()
            (cuts // 324).astype(np.int32).tofile(stream)
            for i in range(0, len(block), 32768):
                diff = block[i:i+32768] - origin
                assert not (diff % 324).any() and np.abs(diff // 324).max() <= 127
                (diff // 324).astype(np.int8).tofile(stream)
    exe = folder / "anchors"
    subprocess.run(["nvcc", "-O3", "-arch=sm_86", "-std=c++17",
                    str(HERE / "anchors.cu"), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], cwd=folder, check=True)


def plan(radii, peaks):
    # Reuse the complete old plan. Only some of the length-60 rows
    # have a larger displacement allowance in this construction.
    pairs, rest, new = nine.plan(radii, peaks)
    direct = {tuple(sorted(ab)) for ab in pairs + rest + new}
    direct.update((0, i) for i in nine.OUTER)
    direct.update((i, i) for i in nine.OUTER)
    direct.update((0, i) for i in nine.MIDDLE)
    direct.update(combinations(nine.MIDDLE, 2))

    def angle(i):
        return HIGH if i in nine.MIDDLE else nine.angle(i)

    for (i, j), p in peaks.items():
        q = radii[i] * radii[j]
        d = angle(i) + angle(j)
        if nine.safe(p, q, d):
            continue
        assert tuple(sorted((i, j))) in direct and nine.safe(p - 12, q, d)
        if i in nine.MIDDLE and j in nine.MIDDLE:
            # At least one ordinary middle row suffices to skip this pair.
            assert nine.safe(p, q, HIGH + nine.angle(j))
    for j in nine.MIDDLE:
        assert nine.safe(peaks[j, 0], radii[j]*radii[0], nine.angle(j))
    return pairs, rest, new


def extra_contacts(lib, workers, x, f, spans, folder):
    # This threshold selects rows for a larger allowance and for the fit.
    # The final check against the 22 directions does not use this threshold.
    start = spans[16][0]
    high = []
    for i in nine.MIDDLE:
        a, b = spans[i]
        e = nine.collect(lib, workers, f[a:b], x[start:], 24)
        assert len(e) == len(np.unique(e[:, 0])) == 3156
        assert np.all((f[a+e[:, 0]].astype(np.int32)*x[start+e[:, 1]]).sum(1) == 24*27)
        e += np.array([a, start], np.int32)
        np.save(folder / f"{i}-16.npy", e)
        high.append(e[:, 0])
    high = np.unique(np.concatenate(high))
    assert len(high) == 9468
    a, b = spans[0]
    # The peak of each of these three comparisons is 32.
    files = []
    for k in range(0, len(high), 2048):
        rows = high[k:k+2048]
        e = nine.collect(lib, workers, f[rows], x[a:b], 32)
        e[:, 0] = rows[e[:, 0]]
        e[:, 1] += a
        path = folder / f"core60_{k:05d}.npy"
        np.save(path, e)
        files.append((5, 0, path))
    for i, j in combinations(nine.MIDDLE, 2):
        u = high[(high >= spans[i][0]) & (high < spans[i][1])]
        w = high[(high >= spans[j][0]) & (high < spans[j][1])]
        e = nine.collect(lib, workers, f[u], x[w], 28)
        e[:, 0], e[:, 1] = u[e[:, 0]], w[e[:, 1]]
        path = folder / f"{i}-{j}.npy"
        np.save(path, e)
        files.append((i, j, path))
    return high, files


def extra_graph(files):
    for i, j, path in files:
        yield i, j, np.load(path, mmap_mode="r", allow_pickle=False)


def first_fit(lib, workers, g, x, spans, radii, peaks, high, folder):
    cap, wt = nine.setup_solver(lib, folder, spans, radii, peaks)
    cap[high] = .02235
    cap = np.r_[cap, np.zeros(22)]
    wt = np.r_[wt, np.zeros(22)]
    for i in nine.MIDDLE:
        e = np.load(folder / f"{i}-16.npy")[:, ::-1].copy()
        e[:, 0] += N - spans[16][0]
        lib.assign(N, N+22, 0, P, ptr(e), len(e), ctypes.c_double(24/np.sqrt(2160)))
    y = nine.normalized(np.vstack([x[:N], x[-22:]]), g)
    dv = np.zeros_like(y)
    lib.fit(len(y), ptr(y), ptr(dv), ptr(cap), ptr(wt), workers, 522, 40)
    return dv[:N].copy(), cap[:N], wt[:N]


def refresh(lib, workers, y, dv, radii, peaks, ids, spans, rest, new, files, folder):
    # The inherited refresh retains the original twelve lists. Add the
    # line constraints again, now with the global indices of the fixed rows.
    lib.refresh()
    u = np.empty(y.shape, np.float32)
    for i in range(0, len(y), 65536):
        j = min(len(y), i+65536)
        z = y[i:j].copy()
        if i < N:
            z[:min(j, N)-i] += dv[i:min(j, N)]
        u[i:j] = z / np.linalg.norm(z, axis=1, keepdims=True)
    for i in nine.MIDDLE:
        e = np.load(folder / f"{i}-16.npy")
        lib.addclose(0, P, ptr(e), len(e), ctypes.c_double(24/np.sqrt(2160)), 1)
    hits = {}
    more = rest + [(i, j) for i, j in new if peaks[i, j] != 28]
    for stream in (nine.graph(folder, ids, spans, more, True), extra_graph(files)):
        for i, j, e in stream:
            take = np.empty(len(e), np.uint8)
            lib.screen(ptr(e), len(e), ptr(u), ptr(take), workers)
            h = e[take.view(bool)]
            if len(h):
                hits.setdefault((i, j), []).append(h)
    for (i, j), blocks in hits.items():
        e = np.concatenate(blocks)
        e = e[np.lexsort((e[:, 1], e[:, 0]))]
        c = ctypes.c_double(peaks[i, j]/np.sqrt(radii[i]*radii[j]))
        a, b = (0, P) if i in nine.MIDDLE else (P, Q)
        lib.addclose(a, b, ptr(e), len(e), c, int(j in (0, 2, 3, 4)))


def proposal(lib, workers, g, x, spans, radii, peaks, ids, high, rest, new, files, folder):
    dv, cap, wt = first_fit(lib, workers, g, x, spans, radii, peaks, high, folder)
    y = nine.normalized(x, g)
    cap[high] = .023
    for last, steps in enumerate((810, 480)):
        refresh(lib, workers, y, dv, radii, peaks, ids, spans, rest, new, files, folder)
        lib.polish(N, ptr(y), ptr(dv), ptr(cap), ptr(wt), workers, steps, 40, last)
    return nine.integer_rays(g, x, spans, radii, dv)


def bounds(x, g, y, spans, radii, ids, high):
    assert y.dtype == np.int64 and y.shape == (N, 45)
    assert y.min() >= -10**12 and y.max() <= 10**12
    assert np.abs(g).max() <= 100 and UNIT == 8748
    form = y.copy()
    form[:, :44] = y[:, :44] @ g
    form[:, 44] *= UNIT
    assert np.abs(form).max() <= 10**13
    norms = np.empty(N, dtype=object)
    core_safe = np.zeros(N, bool)
    limits = np.zeros(N, np.int64)
    outer_large = []
    for j in nine.ORDER[:12]:
        a, b = spans[j]
        limits[a:b] = nine.angle(j)
    limits[high] = HIGH
    for j in nine.ORDER[:12]:
        start, end = spans[j]
        if nine.angle(j) == 0:
            assert np.array_equal(y[start:end], D*x[start:end, :45].astype(np.int64))
        t = UNIT * radii[j]
        for a in range(start, end, 16384):
            b = min(end, a+16384)
            z = form[a:b]
            q = (z.astype(object)*y[a:b]).sum(1)
            assert min(q) > 0
            norms[a:b] = q
            dot = (z*x[a:b, :45]).sum(1).astype(object)
            assert min(dot) > 0

            def close(d):
                # Chord <= (d-1)/10^5 implies angle <= d/10^5 for 1 <= d <= 5605.
                L = np.maximum(d-1, 0).astype(object)
                return (2*10**10*dot)**2 >= ((2*10**10-L*L)**2)*t*q

            assert np.all(close(limits[a:b])), (j, a)
            if j in nine.OUTER:
                core_safe[a:b] = close(1950)
                outer_large.append(np.flatnonzero(~close(4440))+a)
    core_safe[ids] = True
    assert core_safe[P:Q].all()
    roots = np.array([isqrt(t) for t in norms], np.int64)
    assert roots.max() < 10**14
    cuts = {}
    for radius in (36, 53, 72):
        cuts[radius] = np.array([isqrt(UNIT*radius*t) for t in norms], np.int64)
    return form, roots, cuts, np.concatenate(outer_large)


def check_lines(x, g, spans, radii, small, test):
    # Test both signs of eleven vectors against all old rows. For fixed
    # directions one absolute product covers both signs.
    u = x[-22:][[0, *range(2, 12)], :45].astype(np.int64)
    assert np.array_equal(x[-20:-10], -x[-10:]) and np.array_equal(x[-22], -x[-21])
    form = u.copy()
    form[:, :44] = u[:, :44] @ g
    form[:, 44] *= UNIT
    assert np.array_equal(form @ u.T, 36*UNIT*np.eye(11, dtype=np.int64))
    assert np.abs(form).max() <= 10**8
    form = form.T.copy()
    covered = N
    for j in (0, 1, 2, 3, 4, 8, 9):
        block = small[j] if j in small else x[slice(*spans[j])]
        assert np.abs(block.astype(np.int32)).max() <= 8000
        limit = isqrt(36*radii[j]*UNIT**2)
        for k in range(0, len(block), 32768):
            assert 2*np.abs(block[k:k+32768, :45] @ form).max() <= limit
        covered += len(block)
    assert covered == OLD
    e = np.empty((N, 2), dtype=np.int32)
    e[:, 0] = np.arange(N)
    for k in range(len(x)-22, len(x)):
        e[:, 1] = k
        test(36, e)
    print(f"Checked all 22 new rows against {covered:,} original positions", flush=True)


def certify(lib, workers, folder, x, g, f, y, spans, radii, ids, high, files, small,
            pairs, rest, new):
    forms, roots, cuts, large = bounds(x, g, y, spans, radii, ids, high)
    print(f"Angular bounds passed, {len(large)} large outer displacements", flush=True)
    total = 0
    keep = np.ones(N, np.int32)

    def test(radius, e):
        nonlocal total
        if not len(e):
            return
        assert e.dtype == np.int32 and len(e) < 2**31
        fail = np.zeros(len(e), np.int32)
        if radius:
            count = lib.fixed(ptr(e), len(e), ptr(forms), ptr(x), ptr(cuts[radius]),
                              ptr(keep), ptr(fail), workers)
        else:
            count = lib.check(ptr(e), len(e), ptr(forms), ptr(y), ptr(roots),
                              ptr(keep), ptr(fail), workers)
        assert count == 0, (radius, count, e[np.flatnonzero(fail)[:4]])
        total += len(e)

    check_lines(x, g, spans, radii, small, test)
    for j in nine.OUTER:
        a, b = spans[j]
        q = large[(large >= a) & (large < b)].astype(np.int32)
        if len(q):
            near = nine.collect(lib, workers, f[q], x[q], 25)
            test(0, q[near[near[:, 0] < near[:, 1]]])
    for i, j, e in nine.graph(folder, ids, spans, pairs+new+rest):
        test(53 if j in (2, 3, 4) else 0, e)
    for i, j, e in extra_graph(files):
        test(72 if j == 0 else 0, e)
    print(f"Passed {total:,} direct tests before the large core scan", flush=True)
    for k, (i, j, e) in enumerate(nine.graph(folder, ids, spans, [], True)):
        test(72, e)
        if k % 16 == 15:
            print(f"Core blocks checked {k+1}/88", flush=True)
    print(f"Passed {total:,} direct tests including the explicit 22 by {N:,} block", flush=True)


def run(args, folder):
    lib = nine.compile_helpers(args.cxx, folder)
    g, radii, families, tasks, peaks = nine.geometry()
    check_metric(g)
    pairs, rest, new = plan(radii, peaks)
    assert all(peaks[i, 0] == 32 for i in nine.MIDDLE)
    assert all(peaks[i, j] == 28 for i, j in combinations(nine.MIDDLE, 2))
    spans, x, f = nine.recover(args, g, radii, families, tasks)
    small = small_groups(args, g, families, tasks)
    if args.audit_anchors:
        audit_anchors(g, radii, families, tasks, peaks, spans, x, small, folder)
    spans[16] = (len(x), len(x)+22)
    x = np.vstack((x, directions(g)))
    ids = nine.contacts(lib, args, x, f, spans, peaks, new+pairs+rest, folder)
    high, files = extra_contacts(lib, args.workers, x, f, spans, folder)
    if args.cuda:
        nine.cuda_core(x, f, ids, spans, folder)
    else:
        nine.cpu_core(lib, args, x, f, ids, spans, folder)
    if args.rays:
        y = np.ascontiguousarray(np.load(args.rays, allow_pickle=False))
    else:
        y = proposal(lib, args.workers, g, x, spans, radii, peaks, ids, high, rest, new,
                     files, folder)
    certify(lib, args.workers, folder, x, g, f, y, spans, radii, ids, high, files, small,
            pairs, rest, new)
    assert sum(job[2] for job in tasks.values()) == OLD
    moving = sum(spans[i][1]-spans[i][0] for i in nine.MIDDLE+nine.OUTER+nine.INSERT)
    claims = json.loads((HERE / "claims.json").read_text())
    assert claims == [dict(dimension=45, parent=OLD, fixed=OLD-moving, refitted=moving,
                           inserted=22, removed=0, comparison=YU, gain=TOTAL-YU, lower_bound=TOTAL)]
    if args.save:
        np.save(args.save, y)
    print(f"Verified {TOTAL:,} points in 45D, covering {TOTAL*(TOTAL-1)//2:,} pairs", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--cache", help="Optional body cache shared with the nine-group verifier")
    parser.add_argument("--work", help="Parent directory for temporary files, allow 50 GB")
    parser.add_argument("--cuda", action="store_true", help="Use nvcc and sm_86 for core pairs")
    parser.add_argument("--audit-anchors", action="store_true",
                        help="Also test all original anchor products on an sm_86 GPU")
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--save", help="Write certified integer rays in .npy format")
    parser.add_argument("--rays", help="Verify an exported array instead of fitting the rays")
    args = parser.parse_args()
    assert args.workers > 0
    with tempfile.TemporaryDirectory(dir=args.work or ".") as work:
        run(args, Path(work).resolve())
