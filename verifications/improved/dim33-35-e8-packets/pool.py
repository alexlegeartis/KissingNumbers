"""Optional replay of the three-root enumeration for the chosen section."""
import json

import numpy as np

from verify import E8, HERE, WEIGHT, packet, products, require, section


def triples(section, maximum, light, weights):
    # Three roots against a section product can exceed 16 only if one
    # coordinate is a matching root label. Two other contributions are at
    # most 4 and 8 in the absence of another match.
    dots = maximum[:, light]
    require(dots[weights <= 2].max() <= 8 and dots.max() <= 16 and np.all(dots[0] == 0), "root contribution")
    sub = dots[light].copy()
    require(np.all(np.diag(sub) == 8), "same root label")
    np.fill_diagonal(sub, 0)
    require(sub.max() <= 4, "distinct root labels")
    index = {x: j for j, x in enumerate(light)}
    words = []
    for missing in range(4):
        slots = [j for j in range(4) if j != missing]
        allowed = np.ones((len(light),)*3, dtype=bool)
        for word in section[:, slots]:
            # An axial product has just one nonzero entry. With two active
            # blocks each can only contribute eight.
            if 0 in word:
                continue
            require(np.count_nonzero(weights[word] == 1) >= 2, "section type")
            for h in range(3):
                if word[h] not in index:
                    continue
                i, j = (a for a in range(3) if a != h)
                view = allowed.transpose(h, i, j)
                view[index[word[h]]] &= dots[word[i], :, None] + dots[word[j]] <= 8
        for indices in np.argwhere(allowed):
            w = light[indices].tolist()
            w.insert(missing, 0)
            words.append(tuple(w))
    return np.array(sorted(words), dtype=np.int32)


def main():
    data = json.loads((HERE / "section.json").read_text())
    core = np.array(section(data), dtype=np.int32)
    maximum, _ = products(E8["alphabet"]())
    light = np.flatnonzero(WEIGHT == 1)
    words = triples(core, maximum, light, WEIGHT)
    require(len(words) == 162274, "three-root population")
    pool = set(map(tuple, words))
    selected = set()
    for x in range(1, 16):
        for r in range(1, 16):
            h = x + 16*r
            if WEIGHT[h] != 2:
                continue
            group = [int(b) for b in light if b % 16 != x and WEIGHT[b ^ h] == 1]
            require(len(group) == 56, "number of middle labels")
            for b in group:
                for p in (0, 3):
                    text = bytes([p, h, b]).hex()
                    part = set(packet(text, data["orientations"]))
                    require(len(part) == 8 and part <= pool and part.isdisjoint(selected), text)
                    selected.update(part)
    require(len(selected) == 11760*8, "packet population")
    print(f"PASS  {len(pool):,} admissible triples, {len(selected):,} in {len(selected)//8:,} packets")


if __name__ == "__main__":
    main()
