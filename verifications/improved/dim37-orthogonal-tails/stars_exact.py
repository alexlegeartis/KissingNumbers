"""Last eight points of the stars bound. Requires OR-Tools CP-SAT."""

from itertools import combinations

import ortools
from ortools.sat.python import cp_model
from verify import axes, signed


def exact(ok, workers):
    out = []
    into = []
    for i, t in ok:
        z = t | 1 << i
        if not (z >> 34 & 1):
            continue
        for s in signed(z ^ (1 << 34)):
            v = {j: (1 + (i == j)) * (-1 if s >> j & 1 else 1) for j in axes(z)}
            if i == 34:
                out.append(v)
            else:
                into.append(v)
    vertices = out + into
    no = len(out)
    n = len(vertices)
    assert (no, n) == (736, 1056)
    model = cp_model.CpModel()
    use = [model.new_bool_var("") for _ in vertices]

    def total(l):
        return sum(use[i] for i in l)

    for i, j in combinations(range(n), 2):
        a, b = vertices[i], vertices[j]
        if sum(x * b.get(k, 0) for k, x in a.items()) > 4:
            model.add(use[i] + use[j] <= 1)
    lost = []
    for i in range(37):
        if i == 34:
            continue
        for sign in (-1, 1):
            o = [j for j in range(no) if vertices[j].get(i) == sign]
            e = [j for j in range(no, n) if vertices[j].get(i) == 2 * sign]
            if not (o or e):
                continue
            r = model.new_bool_var("")
            lost.append(r)
            for k in o + e:
                model.add(use[k] <= r)
            model.add(total(o) <= 4 * r)
            model.add(total(e) <= 4 * r)
    # The independent clique checks in bound.py prove these redundant inequalities.
    model.add(
        total(
            j
            for j in range(no, n)
            if any(abs(vertices[j].get(k, 0)) == 2 for k in (5, 6, 16, 21))
        )
        <= 16
    )
    model.add(total(range(no, n)) <= 96)
    gain = 4 * total(range(no)) + total(range(no, n)) - 4 * sum(lost)
    model.add(gain >= 81)
    model.maximize(gain)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = workers
    print(
        "OR-Tools",
        ortools.__version__,
        "outgoing",
        no,
        "incoming",
        n - no,
        "root signs",
        len(lost),
        flush=True,
    )
    status = solver.solve(model)
    print("4*out + in - 4*lost >= 81", solver.status_name(status), flush=True)
    if status != cp_model.INFEASIBLE:
        raise RuntimeError("No proof of the required bound")
    print("PASS 37D arbitrary signed stars net at most 40")
