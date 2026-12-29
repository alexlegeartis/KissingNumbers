"""Reproduce the 37D support, parity and saturation calculations."""
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from check import BASE, basis, bits, mask, quotient, require


BODY = (1 << 32) - 1
BLOCKS = [255 << j for j in range(0, 32, 8)]
AXES = range(5)
DATA = json.loads((BASE / "dim34-38-signed-support-extensions/d37.json").read_text())
CHANGE = json.loads((BASE / "dim37-two-octad-extension/exchange.json").read_text())
FULL = sorted((set(DATA["full"]) - set(CHANGE["remove"])) | set(CHANGE["add"]))
MAIN_ROW, MAIN = DATA["dense"][-1]
BANKS = DATA["dense"][:-1]
TAIL = np.array([[(w >> (32+i)) & 1 for i in AXES] for w in FULL])
SIZE = TAIL.sum(axis=1)


def census(executable):
    """Send the 15-bit syndrome columns and full octads to the exhaustive loop."""
    require(MAIN_ROW == [1]*32 + [0]*5 and len(basis(MAIN)) == 17, "main code")
    require(len(FULL) == 2624 and all(w.bit_count() == 8 for w in FULL), "octads")
    _, syndrome, _ = quotient(MAIN, BODY)
    columns = [syndrome(1 << i) for i in range(32)]
    result = subprocess.run([Path(executable).resolve()], text=True, check=True,
                            input=" ".join(map(str, columns + FULL)), stdout=subprocess.PIPE)
    sets = {"P": set(), "M": set(), "N": set()}
    for line in result.stdout.splitlines():
        key, value = line.split()
        sets[key].add(int(value))
    require(sets["N"] == {10518300} and len(sets["M"]) == 400
            and len(sets["P"]) == 88, "support census")
    return sets["M"], sets["P"]


def caps(b):
    return 8 - np.array([(w & (BODY ^ b)).bit_count() for w in FULL])


def original_profiles():
    profiles = set()
    for row, gen in BANKS:
        b = mask(i for i in range(32) if not row[i])
        pair = tuple(i for i in AXES if row[i+32])
        require(len(gen) == 12 and len(pair) == 2 and b in BLOCKS, "bank form")
        profiles.add((b, pair))
    require(len(profiles) == 8, "eight old profiles")
    return profiles


def conditions(b, cap, profiles):
    """Necessary sets of octads exceeding eight for a nonstandard tail."""
    for i in AXES:
        yield ("one", i), SIZE + TAIL[:, i] > cap
    for triple in combinations(AXES, 3):
        count = TAIL[:, triple].sum(axis=1)
        yield ("three", *triple), (count > 0) & (count >= cap)
    for pair in combinations(AXES, 2):
        count = TAIL[:, pair].sum(axis=1)
        if (b, pair) not in profiles:
            yield ("two", *pair), ((count == 1) & (cap == 1)) | ((count == 2) & (cap <= 3))
        else:
            for j in AXES:
                if j not in pair:
                    yield ("cross", *pair, j), (count == 1) & (TAIL[:, j] == 1) & (cap == 2)


def magnitude(shortlist, projected, profiles):
    for b in shortlist | projected:
        cap = caps(b)
        limit = 12
        if b in projected:
            limit = 15 if b in BLOCKS else 28
            for i in AXES:
                require(((cap <= 2) & (TAIL[:, i] == 1)).sum() >= limit, "entry above two")
        for case, violated in conditions(b, cap, profiles):
            require(violated.sum() >= limit, (b, case))
    for b, tail, cost in [(0xbf04, [2,0,2,0,0], 12),
                          (0xff0000, [2,2,0,0,0], 15),
                          (0x2e0035, [2,1,1,1,1], 28)]:
        require((TAIL @ tail > caps(b)).sum() == cost, "deletion witness")
        require((b in projected) == (cost != 12), "main compatibility")
    print("Magnitude test: minimum deletions 12, or 15 with the main code "
          "(28 for a new body support)")


def projection(b):
    """One linear equation for each bit of the projected syndrome."""
    body = BODY ^ b
    dist, syndrome, _ = quotient(MAIN, body)
    allowed = list(map(int, np.flatnonzero(dist >= 4)))
    require(allowed, "empty projection")
    checks = [mask(i for i in bits(body) if syndrome(1 << i) >> j & 1)
              for j in range(len(dist).bit_length()-1)]
    return allowed, checks


def sign_solutions(b, projected, violated):
    allowed, checks = projected
    # Bit 0 is the affine constant. Higher bits are shifted sign variables.
    equations = [(FULL[k] << 1) | 1 for k in np.flatnonzero(violated)]
    for s in allowed:
        pivots = basis(equations + [(w << 1) | (s >> j & 1)
                                    for j, w in enumerate(checks)])
        if 0 in pivots:
            continue
        free = [j for j in range(1, 38) if j not in pivots and not (b >> (j-1) & 1)]
        for assignment in product((0, 1), repeat=len(free)):
            word = 1 | mask(j for j, value in zip(free, assignment) if value)
            for j in sorted(pivots):
                if (pivots[j] & word).bit_count() % 2:
                    word |= 1 << j
            yield word >> 1


def signed(projected, profiles):
    counts = Counter()
    exceptional = {}
    outside = set()
    for b in sorted(projected):
        cap = caps(b)
        proj = projection(b)
        counts[len(proj[1]), len(proj[0])] += 1
        for i in AXES:
            # There is a zero on the octad, so its parity can always be set.
            require(((cap == 2) & (SIZE == 1) & (TAIL[:, i] == 1)).any(), "entry bound")
        words = set()
        for case, violated in conditions(b, cap, profiles):
            if (violated & (SIZE < cap)).any():
                continue
            for word in sign_solutions(b, proj, violated):
                words.add(word & BODY)
                if b not in BLOCKS:
                    outside.add((b, case, word))
        if words:
            exceptional[b] = len(words)
    require(counts == {(7, 1): 48, (8, 2): 24, (8, 6): 12, (8, 13): 4}, "deep counts")
    require(exceptional == dict(zip(BLOCKS, [96, 92, 74, 216])) | {0x2e2e00: 2},
            "exceptional bodies")
    require(outside == {(0x2e2e00, ("one", 3), w) for w in [0x17d8d191d2, 0x82700402d]},
            "outside sign masks")
    print("Signed test: 88 supports,", sum(exceptional.values()), "exceptional bodies,",
          32 * 4096 + 2 * sum(exceptional.values()), "points at most")
    return outside


def saturation(outside, profiles):
    actual = set()
    for row, gen in BANKS:
        body = mask(i for i in range(32) if row[i])
        b = BODY ^ body
        pair = tuple(i for i in AXES if row[i+32])
        require((b, pair) in profiles and all(abs(row[32+i]) == 2 for i in pair)
                and max(quotient(gen, body)[0]) == 4, "bank covering radius")
        actual.add((b, tuple(row[32:])))
    require(len(actual) == 32, "all signed tails")
    for b in BLOCKS:
        pairs = [set(p) for block, p in profiles if block == b]
        require(len(pairs) == 2 and pairs[0].isdisjoint(pairs[1]), "orthogonal tails")
    for b, case, word in outside:
        point = [(0 if b >> i & 1 else (-1 if word >> i & 1 else 1))
                 * (1 + (i == 32 + case[1])) for i in range(37)]
        require(sum(x*x for x in point) == 32, "outside norm")
        for w in FULL:
            values = [abs(point[j]) for j in bits(w)]
            largest = sum(values) - 2*min(values)*((word & w).bit_count() % 2)
            require(largest <= 8, "outside vs full octad")
        conflicts = 0
        for row, gen in BANKS:
            shared = mask(i for i in range(32) if row[i] and point[i])
            offset = word ^ mask(i for i in bits(shared) if row[i] < 0)
            dist, syndrome, _ = quotient(gen, shared)
            tail = sum(x*y for x, y in zip(point[32:], row[32:]))
            maximum = shared.bit_count() - 2*int(dist[syndrome(offset)]) + tail
            conflicts += maximum > 16
        require(conflicts == 8, "outside vs existing banks")
    print("No single insertion with any 24 signed body axes and any real tail")


def main():
    shortlist, projected = census(sys.argv[1])
    profiles = original_profiles()
    magnitude(shortlist, projected, profiles)
    outside = signed(projected, profiles)
    saturation(outside, profiles)


if __name__ == "__main__":
    main()
