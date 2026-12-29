#!/usr/bin/env python3
"""Replay the eight extensions of the signed Gamma72 configurations."""
from hashlib import sha256
from itertools import combinations
import importlib.util
import json
from math import isqrt
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "dim77-85-gamma72-rebuilt"
DIMS = range(77, 85)
if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def parent():
    for name, digest in (
        ("verify.py", "a4244e74abe43710611abe3b7e59facc4a6e279ff69120d3267c997eb2b5b2ea"),
        ("claims.json", "4c3d6a84c9bd3a8e12cf6bffc10d18a673441e68c780c4a25374b9e47e5d4fa2"),
    ):
        assert sha256((BASE / name).read_bytes()).hexdigest() == digest
    spec = importlib.util.spec_from_file_location("signed", BASE / "verify.py")
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    return old


G = parent()


def threshold(a, b):
    """Floor of 8 - (a + b sqrt(2))/3, with integer arrays."""
    assert a.shape == b.shape
    # The square root is irrational for every nonzero b.
    m = int(abs(b).max())
    c = np.array([isqrt(2*j*j) + (j > 0) if j >= 0 else -isqrt(2*j*j)
                  for j in range(-m, m+1)])
    return (24 - a - c[b+m]) // 3


def tails(data, added, d):
    v = G.integers(added[f"{d}_tails"], 2)
    assert v.ndim == 2 and v.shape[1] == max(8, d-72)
    assert 0 < len(v) < 20000
    assert len(np.unique(v, axis=0)) == len(v)
    if d == 82:
        # The 500 base tails are supplied independently of the 510-point code.
        a = G.integers(added["82_base"], 2)
        assert a.shape == (500, 10)
        assert np.array_equal(a[:250], -a[250:])
        dots = a @ a.T
        assert np.all(dots.diagonal() == 4)
        np.fill_diagonal(dots, 0)
        assert dots.max() <= 2
        edge = dots > 0
    else:
        edge, _ = G.tails(data, d)
        a = G.integers(data[f"{d}_a"], 24)
        if d != 83:
            assert not data[f"{d}_b"].any()
            assert np.all((a*a).sum(1) == (8 if d <= 80 else 4))
    if d <= 80:
        assert np.all((v*v).sum(1) == 8)
        if d == 77:
            assert not v[:, 5:].any()
        elif d < 80:
            assert np.all(v[:, d-73:] == v[:, -1:])
        limit = (16 - v @ a.T) // 2
    else:
        assert np.all((v*v).sum(1) == 4)
        if d == 83:
            b = G.integers(data["83_b"], 24)
            assert int(data["83_k"].item()) == 2
            assert np.all((a*a+2*b*b).sum(1) == 36)
            limit = threshold(v @ a.T, v @ b.T)
        else:
            limit = 8 - v @ a.T
    assert limit.min() >= 5 and limit.max() <= 12
    return edge, v, limit


def geometry(data):
    frame = G.geometry(data)
    M, offsets, K, _, _, _, _ = frame
    points = G.triples(M, offsets, K)
    links = (G.triplet_conflicts(points, len(offsets)), G.cross_conflicts(points, frame),
             (points[:, 0] == K[2]).reshape(-1, 13824))
    leech = G.parent()
    _, a = G.labels(leech, data["a_basis"], "A")
    _, b = G.labels(leech, data["b_basis"], "B")
    pairing = ((a @ leech["F"]) @ b.T % 2).astype(bool)
    return frame, points, links, pairing


def check_orbits(orbits, n, M, pairing, K):
    # A root line is 24 times its A index plus the rank of its B label.
    assert orbits.ndim == 2 and orbits.shape[1] == 4 and len(orbits) <= 3000000
    assert 0 <= orbits[:, 3].min() and orbits[:, 3].max() < n
    lines = orbits[:, :3]
    assert 24 <= lines.min() and lines.max() < 4096*24
    a, j = divmod(lines, 24)
    assert not np.isin(a, K).any()
    b = M[a, j]
    colors = (a[:, 0] ^ a[:, 2])*4096 + (a[:, 1] ^ a[:, 2])
    t = np.bitwise_xor.reduce(b, axis=1)
    # Prove the horizontal depth directly for every represented coset.
    for color in np.unique(colors):
        i, j = divmod(int(color), 4096)
        assert i and j and i != j
        plane = np.array([i, j, i ^ j])
        used = np.unique(t[colors == color])
        assert not pairing[plane[:, None], used].any()
        assert not pairing[plane[:, None], M[plane].ravel()].any()
        for x, y in combinations(plane, 2):
            assert not np.isin(M[x, :, None] ^ M[y, None, :], used).any()


def write_geometry(f, frame, points):
    M, offsets, K, coords, six, eight, roots = frame
    for v in (roots, six, eight):
        assert abs(v).max() <= 8
        v.astype(np.int8).tofile(f)
    # Enumerate base triples in exactly the order used by the base masks.
    table = np.full((4096, 4096), -1, np.int32)
    table[np.arange(1, 4096)[:, None], M[1:]] = np.arange(24)
    for start in range(0, len(points), 200000):
        z = points[start:start+200000]
        h = z[:, 0, None] ^ np.array([K[0], K[1], 0])
        rank = table[h, z[:, 1:]]
        assert rank.min() >= 0
        (24*h+rank).astype(np.int32).tofile(f)
    # Fix the cyclic coordinates of every two-block profile by its syndrome.
    positions = []
    for p, q in G.ORDERED:
        choices = []
        for i, j in G.ORDERED:
            a = [0]*3
            a[i], a[j] = K[p], K[q]
            if (a[0] ^ a[2], a[1] ^ a[2]) == tuple(K[:2]):
                choices.append((p, q, i, j))
        assert len(choices) == 1
        positions.extend(choices)
    for arr in (positions, offsets, coords, M[K], K[:, None]*24+np.arange(24)):
        np.asarray(arr, dtype=np.int32).tofile(f)


def write_case(f, d, src, v, limit, orbits):
    n = limit.shape[1]
    np.array([d, n, len(v), len(orbits)], np.int32).tofile(f)
    src[f"{d}_address"].astype(np.int32).tofile(f)
    G.marked(src, f"{d}_triple", n, 13824).tofile(f)
    for name, size, bits in (("double", 3072, 4), ("mixed", 3456, 2)):
        flags = G.marked(src, f"{d}_{name}", n, size*bits).reshape(n, size, bits)
        flags.any(axis=2).astype(np.uint8).tofile(f)
    orbits.astype(np.int32).tofile(f)
    for i in range(0, len(v), 256):
        a = v[i:i+256] @ v.T
        upper = (16-a)//2 if d <= 80 else 8-a
        assert upper.min() >= 4
        np.column_stack((limit[i:i+256], upper)).astype(np.uint8).tofile(f)


def replay():
    results = []
    previous = json.loads((BASE / "claims.json").read_text())
    with tempfile.TemporaryDirectory() as work:
        exe = Path(work)/"check"
        subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3", "-march=native",
                        "-fopenmp", str(HERE/"check.cpp"), "-o", str(exe)], check=True)
        tables = Path(work)/"input.bin"
        with (np.load(BASE/"witness.npz", allow_pickle=False) as data,
              np.load(HERE/"added.npz", allow_pickle=False) as added,
              tables.open("wb") as f):
            frame, points, links, pairing = geometry(data)
            write_geometry(f, frame, points)
            for d, prev in zip(DIMS, previous[:8], strict=True):
                assert d == prev["dimension"]
                src = added if d == 82 else data
                edge, v, limit = tails(data, added, d)
                triple, doubles, mixed = G.assignment(src, d, edge, frame, links)
                kept = G.CORE+len(edge)+triple+doubles+mixed
                if d != 82:
                    assert kept == prev["lower_bound"]-prev["extra"]
                orbits = G.integers(added[f"{d}_orbits"], 4096*24)
                check_orbits(orbits, len(v), frame[0], pairing, frame[2])
                write_case(f, d, src, v, limit, orbits)
                total = kept + 8*len(orbits)
                results.append(dict(dimension=d, previous=prev["lower_bound"],
                                    withdrawn=prev["withdrawn"], pure=len(edge),
                                    triple=triple, six_six=doubles, four_eight=mixed,
                                    added=8*len(orbits), lower_bound=total,
                                    gain=total-prev["lower_bound"]))
                print(f"{d}D  {total:,}  (+{total-prev['lower_bound']:,})", flush=True)
        del frame, links, points, pairing
        env = os.environ.copy()
        env.setdefault("OMP_NUM_THREADS", "8")
        subprocess.run([str(exe), str(tables)], env=env, check=True)
    for row in results:
        assert row["lower_bound"] > max(row["previous"], row["withdrawn"])
    return results


if __name__ == "__main__":
    rows = replay()
    assert rows == json.loads((HERE/"claims.json").read_text())
    print("PASS. Published Gamma72 minimum and equatorial shell count inherited.")
