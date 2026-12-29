"""Sharp dimension threshold for extending the five 40D sign banks."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, product
from pathlib import Path
import argparse
import json
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "verifications/improved"
OCTETS = [255 << (8*i) for i in range(5)]
FULL = (1 << 40) - 1
FOUR = [x for x in range(256) if x.bit_count() == 4]


def require(test, label):
    if not test:
        raise ValueError(label)


def inputs():
    data = json.loads((BASE / "dim38-40-two-projective-lines/dense.json").read_text())
    banks = []
    for i, (row, generators) in enumerate(data["banks40"]):
        support = sum(1 << j for j, v in enumerate(row) if v)
        offset = sum(1 << j for j, v in enumerate(row) if v < 0)
        require(support == FULL ^ OCTETS[i] and len(generators) == 17 and
                all(x & ~support == 0 for x in generators), "octet order")
        banks.append((support, offset, generators))
    require(len(banks) == 5, "bank count")
    return banks


def parity_rows(support, generators):
    """Basis of parity checks for the restriction of the code to support."""
    echelon = {}
    for g in generators:
        x = g & support
        while x:
            j = x.bit_length() - 1
            if j not in echelon:
                echelon[j] = x
                break
            x ^= echelon[j]
    rows = []
    for j in range(support.bit_length()):
        if not (support >> j & 1) or j in echelon:
            continue
        row = 1 << j
        for k in sorted(echelon):
            if (echelon[k] & row).bit_count() & 1:
                row |= 1 << k
        rows.append(row)
    return rows


def columns(support, checks):
    return [sum((h >> j & 1) << i for i, h in enumerate(checks))
            for j in range(support.bit_length()) if support >> j & 1]


def line(bank, rank=17):
    m, _, generators = bank
    rows = parity_rows(m, generators)
    require(len(rows) == 32-rank and len(generators) == rank and
            all((x & g).bit_count() % 2 == 0 for x in rows for g in generators),
            "rank and checks")
    for basis in (generators, rows):
        words = [0]
        for g in basis:
            words.extend([x ^ g for x in words])
        require(min(x.bit_count() for x in words[1:]) == 8, "code and dual distance")
    return " ".join(map(str, columns(m, rows))) + "\n"


def invoke(exe, mode, text):
    result = subprocess.run([exe, mode], input=text, stdout=subprocess.PIPE,
                            text=True, check=True)
    return list(map(int, result.stdout.split()))


def small(exe, row):
    choices = invoke(exe, "small", row)
    require(len(set(choices)) == len(choices) == 88 and
            all(x.bit_count() == 8 for x in choices), "eight-deletion masks")
    histogram = Counter((x & y).bit_count() for x, y in combinations(choices, 2))
    require(histogram == {0: 1092, 2: 1776, 4: 960}, "intersection spectrum")
    return choices


def shape(mask):
    return tuple((mask & b).bit_count() for b in OCTETS)


def index(i, masks):
    """Restore the zero octet and sort by the numbers of omissions per octet."""
    low = (1 << (8*i))-1
    groups = defaultdict(list)
    for x in masks:
        y = (x & low) | ((x & ~low) << 8)
        groups[shape(y)].append(y)
    return groups


def matches(profile, ids, table):
    """Join projected masks on their shared octets."""
    records = {}
    for i in ids:
        key = profile[:i] + (0,) + profile[i+1:]
        records[i] = table[i].get(key, [])
    i = ids[0]
    if len(ids) == 1:
        require(profile[i] == 4, "unconstrained octet")
        return [x | y << (8*i) for x in records[i] for y in FOUR]
    j = ids[1]
    buckets = defaultdict(list)
    for x in records[i]:
        buckets[x & ~OCTETS[j]].append(x)
    merged = [x | y for y in records[j] for x in buckets[y & ~OCTETS[i]]]
    for k in ids[2:]:
        allowed = set(records[k])
        merged = [x for x in merged if x & ~OCTETS[k] in allowed]
    return merged


def candidates(u, eight, ten):
    for profile in product(range(u+1), repeat=5):
        if sum(profile) != 8+u:
            continue
        sizes = [8+u-x for x in profile]
        if 9 in sizes:
            continue
        if 8 in sizes:
            # At such an index the other four octets must be 4+4 or 8.
            required = sorted([u, 4, 4, 0, 0])
            if sorted(profile) != required:
                continue
        if 10 in sizes:
            yield matches(profile, [i for i, s in enumerate(sizes) if s == 10], ten)
        elif 8 in sizes:
            yield matches(profile, [i for i, s in enumerate(sizes) if s == 8], eight)
        else:
            # The 11-deletion search checked all cases of this type.
            require(u == 6 and sorted(profile) == [2, 3, 3, 3, 3], "eleven deletions")


def constraints(bank, omitted):
    """Return equations on the original 40 sign bits with all allowed right sides."""
    m, offset, generators = bank
    support = m & ~omitted
    checks = parity_rows(support, generators)
    need = (support.bit_count()-15)//2
    close = {0}
    cols = columns(support, checks)
    for _ in range(need-1):
        close |= {x ^ a for x in close for a in cols}
    shift = sum(((h & offset).bit_count() & 1) << i for i, h in enumerate(checks))
    return checks, [x ^ shift for x in range(1 << len(checks)) if x not in close]


def solutions(groups, pivots, consistent):
    if not groups:
        # The new coordinates are free. There are exactly 32 active signs.
        consistent.append(pivots)
        return 1 << (32-len(pivots))
    rows, labels = groups[0]
    result = 0
    for label in labels:
        basis = pivots.copy()
        for i, h in enumerate(rows):
            x = h | ((label >> i & 1) << 40)
            while x & FULL:
                k = (x & FULL).bit_length()
                if k not in basis:
                    basis[k] = x
                    break
                x ^= basis[k]
            if x == 1 << 40:
                break
        else:
            result += solutions(groups[1:], basis, consistent)
    return result


def shortest_check(systems):
    """Find a nonconstant linear form on the support that is fixed on the union."""
    # The coefficient part is identical in each successful elimination.
    rows = []
    for pivot, equation in systems[0].items():
        mask = equation & FULL
        require(all((b[pivot] & FULL) == mask for b in systems), "common row space")
        bits = sum((b[pivot] >> 40) << j for j, b in enumerate(systems))
        rows.append((mask, bits))
    # A sum of rows is constant on the union iff its right sides are all equal.
    all_ones = (1 << len(systems))-1
    space = [(0, 0)]
    for m, z in rows:
        space.extend([(x ^ m, y ^ z) for x, y in space])
    return min(x.bit_count() for x, y in space if x and y in (0, all_ones))


def census(exe, banks, rows, eight, ten):
    for u, before, after in [(4, 128, 128), (5, 1344, 0), (6, 3001928, 12832)]:
        total = 0
        survivors = []
        for batch in candidates(u, eight, ten):
            if batch:
                total += len(batch)
                survivors.extend(invoke(exe, "filter", "".join(rows) +
                                        "\n".join(map(str, batch)) + "\n"))
        require((total, len(survivors), len(set(survivors))) == (before, after, after),
                (u, total, len(survivors)))
        hist = Counter()
        lengths = Counter()
        for x in survivors:
            groups = sorted((constraints(b, x) for b in banks), key=lambda t: len(t[1]))
            require(groups[0][1], "projected distances")
            consistent = []
            hist[solutions(groups, {}, consistent)] += 1
            if consistent:
                lengths[shortest_check(consistent)] += 1
        expected = {0: 128} if u == 4 else {} if u == 5 else {
            0: 12776, 1 << 22: 16, 1 << 23: 32, 1 << 24: 8}
        require(hist == expected, (u, hist))
        require(lengths == ({4: 40, 6: 16} if u == 6 else {}), "fixed parities")
        print(f"{u} new axes used, {total:,} masks joined, {after:,} pass individually,"
              f" {sum(x*n for x, n in hist.items()):,} signed vectors")


def check_example(banks):
    """Check all 655,360 products with one 46D vector without quotient arithmetic."""
    support = (FULL ^ 0x21e1e1e100) | (63 << 40)
    negative = 0xc004000080
    require(support.bit_count() == 32 and negative & ~support == 0, "example")
    maxima = []
    for m, offset, generators in banks:
        common = m & support
        words = [offset ^ negative]
        for x in generators:
            words.extend([w ^ x for w in words])
        maxima.append(common.bit_count() - 2*min((x & common).bit_count() for x in words))
    require(maxima == [14, 16, 16, 16, 16], "example products")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    banks = inputs()
    check_example(banks)
    short = json.loads((BASE / "dim35-37-octad-rebuild/d37.json").read_text())["dense"][-1][1]
    rm = [sum(1 << i for i in range(32) if i & j == j)
          for j in range(32) if j.bit_count() <= 2]
    rows = list(map(line, banks))
    m = (1 << 32)-1
    with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(args.jobs) as pool:
        exe = Path(folder) / "project"
        subprocess.run(["g++", "-std=c++17", "-O3", HERE / "project.cpp", "-o", exe],
                       check=True)
        invoke(exe, "rm", line((m, 0, rm), 16))
        flags = list(pool.map(lambda s: small(exe, s), rows + [line((m, 0, short))]))
        eight = [index(i, flags[i]) for i in range(5)]
        for groups in eight:
            counts = Counter()
            for profile, masks in groups.items():
                counts[tuple(sorted(profile))] += len(masks)
            require(counts == {(0, 0, 0, 4, 4): 84, (0, 0, 0, 0, 8): 4}, "octet types")
        print("PASS  Small projections for six rank-17 codes and RM(2,5)", flush=True)
        large = list(pool.map(lambda s: invoke(exe, "large", s), rows))
        ten = [index(i, masks) for i, masks in enumerate(large)]
        census(exe, banks, rows, eight, ten)
    print("PASS  First extension in dimension 46")
    print("PASS  Fixed parity on four positions for 40 supports and six for 16 supports")


if __name__ == "__main__":
    main()
