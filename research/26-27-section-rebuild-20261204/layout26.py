"""Exact whole-support layout optimum for the 26D section."""

import argparse
from itertools import combinations, permutations, product
import json
from pathlib import Path

import numpy as np

from sections import load_chart


def first_clique(supports, weights, target):
    n = len(supports)
    adj = [sum(1 << j for j, t in enumerate(supports) if i != j and len(s & t) <= 2)
           for i, s in enumerate(supports)]
    nodes = 0

    def find(p, need, chosen):
        nonlocal nodes
        nodes += 1
        if need <= 0:
            return chosen
        # Greedy coloring of the compatibility graph. A clique takes at most
        # one vertex from each color; sum the maximum weights of its colors.
        todo, prefix, order = p, [], []
        bound = 0
        while todo:
            free = todo
            colour_weight = 0
            while free:
                bit = free & -free
                v = bit.bit_length()-1
                order.append(v)
                colour_weight = max(colour_weight, weights[v])
                prefix.append(bound + colour_weight)
                todo ^= bit
                free = (free ^ bit) & ~adj[v]
            bound += colour_weight
        for v, cap in zip(reversed(order), reversed(prefix)):
            if cap < need:
                break
            found = find(p & adj[v], need-weights[v], [*chosen, v])
            if found is not None:
                return found
            p ^= 1 << v
        return None

    ans = find((1 << n)-1, target, [])
    return ans, nodes


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument('certificate', type=Path)
    a.add_argument('blocks', type=Path)
    args = a.parse_args()
    p, _, _, ext, data, _ = load_chart(26, args.blocks, args.certificate)
    tpl = np.array(data['template_numerators_and_denominators'], dtype=np.int64)
    t, d = tpl[:, :5], tpl[:, 5]
    assert np.all(2*abs(t) <= d[:, None])
    signs = np.array(list(product((-1, 1), repeat=4)))
    tetrads = [s for s in combinations(range(10), 4) if (p[:, s] @ signs.T).max() <= 4]
    chambers = []
    absolute_templates = np.array([abs(t[:, i]) for i in permutations(range(5))])
    for support in combinations(range(10), 5):
        normals = np.unique(p[:, support], axis=0)
        signs, mult = np.unique(abs(normals), axis=0, return_counts=True)
        complete = signs[mult == 1 << np.count_nonzero(signs, axis=1)]
        # On a complete sign orbit, taking a maximum over the signs is exact.
        # A chamber rejected here cannot pass its actual projected exterior.
        eligible = np.all(absolute_templates @ complete.T <= 2*d[None, :, None], axis=(1, 2))
        if eligible.any():
            # On every surviving support all signed permutations are safe.
            assert eligible.all() and np.max(np.sum(abs(normals), axis=1)) <= 4
            chambers.append(support)
    assert (len(tetrads), len(chambers)) == (70, 8)
    # Tetrad/tetrad conflict for overlap >= 3 by choosing all-positive signs.
    # For any chamber's three or four projected coordinates, some row exceeds
    # the tetrad contact threshold when aligned with a tetrad sign pattern.
    for k in (3, 4):
        assert all(np.any(abs(t[:, inds]).sum(1) > d) for inds in combinations(range(5), k))
    audited = {}
    for k in (3, 4, 5):
        signs = list(product((-1, 1), repeat=k))
        rhs = np.array([t[:, inds]*s for inds in permutations(range(5), k) for s in signs])
        checks = 0
        for i in combinations(range(5), k):
            dot = rhs @ t[:, i].T
            assert np.all(np.any((dot > 0) & (4*dot*dot > d[:, None]*d), axis=(1, 2)))
            checks += len(rhs)
        audited[k] = checks
    sets = [frozenset(s) for s in [*chambers, *tetrads]]
    stock = [frozenset(s) for s in [*data['five_coordinate_supports'],
                                    *data['four_coordinate_supports']]]
    assert set(stock).issubset(sets) and all(len(a & b) <= 2 for a, b in combinations(stock, 2))
    assert sum(26 if len(s) == 5 else 16 for s in stock) == 328
    ans, nodes = first_clique(sets, [26]*len(chambers) + [16]*len(tetrads), 329)
    assert ans is None
    print(json.dumps({'tetrad_supports': len(tetrads), 'chamber_supports': len(chambers),
                      'orientation_conflicts_by_overlap': audited, 'branch_nodes': nodes,
                      'section_max_including_axes': 348, 'whole_layout_max': ext+348},
                     sort_keys=True))


if __name__ == '__main__':
    main()
