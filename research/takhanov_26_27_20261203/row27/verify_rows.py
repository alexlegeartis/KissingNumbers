"""Audit signed row midpoints and square exchanges using the pinned 27D certificate."""
import hashlib
import itertools
from collections import Counter, defaultdict
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np


def pinned(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected input: {path}")


def census(binary, directory, guards):
    guards.astype(np.int32).tofile(directory / "guards")
    out = directory / "edges"
    subprocess.run([binary, directory / "shell", directory / "rows", directory / "guards", out], check=True)
    found = np.loadtxt(out, dtype=np.int32)
    return {(min(i, j), max(i, j)): int(mask) for i, j, mask in found}


def verify_fixed(shell, octad, complement, edges, deleted_elsewhere):
    assert len(edges) == 672 and sum(m.bit_count() for m in edges.values()) == 2688
    groups = defaultdict(set)
    for (i, j), mask in edges.items():
        assert mask == 240  # four signed tails in a single coordinate plane
        assert i not in deleted_elsewhere and j not in deleted_elsewhere
        groups[tuple(shell[i, octad])].update([i, j])
    for indices in groups.values():
        u = shell[sorted(indices)][:, complement]
        gram = u @ u.T
        assert set(np.unique(gram)) == {-64, 0, 64}
        assert np.all((gram == -64).sum(1) == 1) and np.all((gram == 64).sum(1) == 1)
    assert Counter(map(len, groups.values())) == {12: 4, 16: 12}
    print("Fixed guards: 16 eligible heads; the signed row layer gains at most 64.")


def packet_options(shell, groups, octad, edges, tails, pure, fibre_deletions, source_rows):
    words = {tuple(t): i for i, t in enumerate(tails)}
    planes = []
    for a, b in itertools.combinations(range(3), 2):
        lines = []
        for sign in (-1, 1):
            t = np.zeros(3, dtype=int)
            t[a], t[b] = 4, 4*sign
            lines.append([words[tuple(t)], words[tuple(-t)]])
        planes.extend([lines, lines[::-1]])
    live_heads = {tuple(shell[i, octad]) for i, j in edges}
    assert len(live_heads) == 48
    source_rows = {row.tobytes() for row in source_rows}
    matches = set()
    profiles = []
    competing = 0
    total_packets = 0
    for group in groups:
        head = tuple(shell[group[0], octad])
        if head not in live_heads:
            continue
        gram = shell[group] @ shell[group].T
        assert np.all((gram == 0).sum(1) == 1)
        axes = [(group[i], group[j]) for i, j in zip(*np.where(np.triu(gram == 0, 1)))]
        assert len(axes) == 16
        choices = []
        costs = set()
        for (a, b), (c, d) in itertools.combinations(axes, 2):
            for first, second in planes:
                edges_needed = [(a, c, first), (b, d, first), (a, d, second), (b, c, second)]
                if not all(edges.get((min(i, j), max(i, j)), 0) >> t & 1
                           for i, j, ts in edges_needed for t in ts):
                    continue
                assert not (set((a, b, c, d)) & fibre_deletions)
                packet = np.array([np.r_[(shell[i] + shell[j]) // 2, tails[t]]
                                   for i, j, ts in edges_needed for t in ts], dtype=np.int32)
                products = packet @ packet.T
                assert np.all(np.diag(products) == 128) and np.triu(products, 1).max() <= 64
                rows = {r.tobytes() for r in packet}
                if rows <= source_rows:
                    matches.update(rows)
                choices.append(packet)
                costs.add(tuple(np.flatnonzero((packet @ pure.T > 64).any(0))))
        if not choices:
            continue
        for a, b in itertools.combinations(choices, 2):
            cross = a @ b.T
            assert np.any((cross > 64) & (cross < 128))
            competing += 1
        assert len(costs) == 1
        profiles.append(costs.pop())
        total_packets += len(choices)
    assert total_packets == 816 and competing == 8520 and matches == source_rows
    assert Counter(map(len, profiles)) == {0: 16, 8: 24}
    return profiles


def verify_charges(profiles, shell, pure, restorable):
    # Every demand must be matched to a distinct row that its selection removes.
    demands = [p for p in profiles if p for _ in range(4)]
    cross = shell[restorable] @ pure[:, :24].T
    demands.extend(tuple(np.flatnonzero(row > 64)) for row in cross)
    guards = {}
    def place(i, seen):
        for g in demands[i]:
            if g in seen:
                continue
            seen.add(g)
            if g not in guards or place(guards[g], seen):
                guards[g] = i
                return True
        return False
    assert len(demands) == 736
    for i in range(len(demands)):
        assert place(i, set())
    assert len(guards) == len(set(guards.values())) == 736
    assert all(g in demands[i] for g, i in guards.items())
    print("Variable guards: 816 packets, 40 heads, 736 distinct charges; maximum net row gain 64.")


def main(source):
    pinned(source / "common.py", "939e7a55f8e3f364ba563ad4a9a0b56e533aaa70ab93d61daad5ab298144fca2")
    path = source / "data/d27_certificate.npz"
    pinned(path, "8b704bb49503e3a4f6ad6b567690a7a2a9abfb30600f453313eb0510e6d29a94")
    sys.path.insert(0, str(source))
    from common import I, J, leech_shell
    shell = leech_shell().astype(np.int32)
    with np.load(path, allow_pickle=False) as z:
        added = z["added_integer"].astype(np.int32)
        row_ids = z["midpoint_rows"].ravel()
        ends = z["midpoint_endpoints"]
        deleted = set(z["deleted_leech_indices"])
    i2 = (added[:, I]**2).sum(1)
    j2 = (added[:, J]**2).sum(1)
    row = (i2 == 64) & (j2 == 32)
    fibre = (i2 == 32) & (j2 == 64)
    assert len(added) == 26796 and row.sum() == 128 and fibre.sum() == 25088
    assert set(ends.ravel()) == deleted and len(deleted) == 13248
    fibre_deleted = set(ends[fibre[row_ids]].ravel())
    fixed_deleted = set(ends[~row[row_ids]].ravel())
    restorable = np.array(sorted(fixed_deleted - fibre_deleted))
    assert len(restorable) == 640 and len(fixed_deleted) == 13184
    active = np.flatnonzero((shell[:, I]**2).sum(1) == 64)
    _, group_id, counts = np.unique(shell[active][:, I], axis=0, return_inverse=True, return_counts=True)
    assert len(counts) == 2160 and (counts == 32).all()
    groups = active[np.argsort(group_id)].reshape(-1, 32)
    tails = np.array([[s if i == a else t if i == b else 0 for i in range(3)]
                      for a, b in itertools.combinations(range(3), 2)
                      for s, t in itertools.product((-4, 4), repeat=2)], dtype=np.int32)
    with tempfile.TemporaryDirectory() as work:
        directory = Path(work)
        binary = directory / "row_edges"
        subprocess.run(["c++", "-O3", "-std=c++17", str(Path(__file__).with_name("row_edges.cpp")),
                        "-o", binary], check=True)
        shell.tofile(directory / "shell")
        groups.astype(np.int32).tofile(directory / "rows")
        fixed = census(binary, directory, added[~row])
        verify_fixed(shell, I, J, fixed, fixed_deleted)
        free = census(binary, directory, added[fibre])
        assert len(free) == 16352
        pure = added[~(row | fibre)]
        profiles = packet_options(shell, groups, I, free, tails, pure, fibre_deleted, added[row])
        verify_charges(profiles, shell, pure, restorable)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
