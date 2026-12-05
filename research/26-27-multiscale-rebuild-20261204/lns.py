"""Optimize simultaneous replacements of many complete native projection classes."""

import argparse
from collections import Counter
from pathlib import Path
import time

import numpy as np
from ortools.sat.python import cp_model


def good_pairs(a, b):
    return a.astype(np.float32) @ b.astype(np.float32).T <= 64


class Model:
    def __init__(self, path):
        data = np.load(path, allow_pickle=False)
        self.__dict__.update({s: data[s] for s in data.files})
        self.scale = int(getattr(self, "scale", 1))
        self.bank_count, self.weight, _ = self.w.shape
        self.pair_scale = self.scale**2
        self.f = self.rows.astype(np.float32)
        self.classes = [int(c) for c in self.active]
        self.class_rows = [np.flatnonzero(self.cls == c) for c in range(len(self.w))]
        self.width = len(self.classes)
        self.d = self.fixed.shape[1]
        self.paid_conflicts = np.zeros((len(self.rows), len(self.paid)), dtype=bool)
        if len(self.paid):
            same = (self.w.reshape(-1, 16).astype(np.float32) @
                    self.paid[:, self.j].astype(np.float32).T).reshape(self.bank_count, self.weight, -1).max(1)
            self.paid_conflicts = (self.f @ self.paid[:, self.k].astype(np.float32).T
                                   + self.scale*same[self.cls]) > 64*self.scale
        self.fraction_conflicts = np.zeros((len(self.rows), 0), dtype=bool)
        if len(self.paid) and len(self.frac):
            assert not np.any(self.frac[:, self.j])
            self.fraction_conflicts = self.rows.astype(np.int64) @ self.frac[:, self.k].T > 64*self.scale*self.den
        self.baseline = int(self.baseline)
        self.held = np.flatnonzero(self.old)
        self.conflicts = np.empty((len(self.rows), len(self.held)), dtype=bool)
        for start in range(0, len(self.rows), 256):
            slab = slice(start, start+256)
            self.conflicts[slab] = (self.f[slab] @ self.f[self.held].T
                                   + self.pair_scale*self.cross[self.cls[slab, None], self.cls[self.held]]) > 64*self.pair_scale
        # A conflicting comparison to the candidate itself is expected here.
        ch = self.cls[self.held]
        by_cls = np.array([self.conflicts[:, ch == c].any(1) for c in self.classes]).T
        by_cls |= self.cls[:, None] == self.active
        self.masks = [int.from_bytes(b, 'little') for b in np.packbits(by_cls, axis=1, bitorder='little')]
        self.map_class = {c: i for i,c in enumerate(self.classes)}
        self.native_sets = list(Counter(m for q, m in enumerate(self.masks) if not self.old[q]).items())
        self.root_n = np.bincount(self.cls[self.held], minlength=self.bank_count)

    def fill(self, mask):
        return np.fromiter((i for i, a in enumerate(self.masks) if a & mask == a), dtype=np.int64)

    def bound(self, mask):
        q = self.fill(mask)
        locations = self.cls[q]
        caps = np.bincount(locations, minlength=self.bank_count)
        caps = np.minimum(caps, 2*(self.d-16))
        ref = sum(self.root_n[c] for i,c in enumerate(self.classes) if mask>>i&1)
        return int(caps.sum())-int(ref), len(q), q

    def solve(self, mask, q, args):
        owners = self.cls[q]
        free = np.array([c for i,c in enumerate(self.classes) if mask>>i&1])
        local_base = self.old[q].sum()
        assert local_base == self.root_n[free].sum()
        if len(q) > args.max_rows:
            return 'too_large', 0, None
        if len(q) <= local_base:
            return 'empty', 0, None
        v = self.rows[q]
        qp = self.paid_conflicts[q]
        qf = self.fraction_conflicts[q]
        # Every literal old paid row is retained unless a selected donor
        # forces it out. No separate pruning or class multiplicity is applied.
        ptest, ftest = qp.any(0), qf.any(0)
        mod = cp_model.CpModel()
        x = [mod.new_bool_var('') for _ in q]
        pv = [mod.new_bool_var('') for _ in np.flatnonzero(ptest)]
        fv = [mod.new_bool_var('') for _ in np.flatnonzero(ftest)]
        base = self.weight*int(local_base)+len(pv)+len(fv)
        value = self.weight*sum(x)+sum(pv)+sum(fv)
        mod.add(value >= base+1)
        for c in free:
            ix = np.flatnonzero(owners == c)
            if len(ix):
                mod.add(sum(x[i] for i in ix) <= 2*(self.d-16))
        # Compactly store the conflict lists as implications under a choice.
        f = v.astype(np.float32)
        for i in range(0, len(v), 128):
            slab = slice(i,i+128)
            bad = f[slab] @ f[i:].T + self.pair_scale*self.cross[owners[slab, None], owners[None, i:]] > 64*self.pair_scale
            bad = np.triu(bad, 1)
            for k, row in enumerate(bad, start=i):
                ys = np.flatnonzero(row)+i
                if len(ys):
                    mod.add_bool_and([~x[j] for j in ys]).only_enforce_if(x[k])
        for table, vs in ((qp[:, ptest], pv), (qf[:, ftest], fv)):
            for i, row in enumerate(table.T):
                mod.add_bool_and([~x[j] for j in np.flatnonzero(row)]).only_enforce_if(vs[i])
        for i, var in enumerate(x):
            mod.add_hint(var, bool(self.old[q[i]]))
        for var in [*pv, *fv]:
            mod.add_hint(var, True)
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = args.workers
        solver.parameters.random_seed = args.seed
        solver.parameters.max_time_in_seconds = args.seconds
        solver.parameters.symmetry_level = 1
        status = solver.solve(mod)
        if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return solver.status_name(status), 0, None
        selected = q[[solver.boolean_value(var) for var in x]]
        pkeep, fkeep = np.ones(len(self.paid), dtype=bool), np.ones(len(self.frac), dtype=bool)
        pkeep[ptest] = [solver.boolean_value(var) for var in pv]
        if len(qf.T):
            fkeep[ftest] = [solver.boolean_value(var) for var in fv]
        keep_old = self.held[~np.isin(self.cls[self.held], free)]
        chosen = np.r_[keep_old, selected]
        out, anum, aden = self.expand(chosen, pkeep)
        final_frac, final_den = np.r_[self.frac[fkeep], anum], np.r_[self.den[fkeep], aden]
        gain = len(out) + len(final_frac) - self.baseline
        assert gain >= 1
        return solver.status_name(status), gain, (out, final_frac, final_den, free, chosen)

    def expand(self, ids, pkeep):
        n = len(ids)*self.weight
        g = np.zeros((n, self.d), dtype=np.int64)
        g[:, self.j] = self.w[self.cls[ids]].reshape(n, -1)*self.scale
        g[:, self.k] = np.repeat(self.rows[ids], self.weight, axis=0)
        integral = np.all(g % self.scale == 0, axis=1)
        return (np.r_[self.fixed, self.paid[pkeep], (g[integral]//self.scale).astype(np.int16)],
                g[~integral], np.full(int((~integral).sum()), self.scale, dtype=np.int64))


def go(args):
    md = Model(args.model)
    rng = np.random.default_rng(args.seed)
    m_all = (1<<md.width)-1
    by_weight = np.array([w for _, w in md.native_sets], dtype=float)
    by_size = np.array([m.bit_count() for m,_ in md.native_sets])
    # Start with small cross-class obstruction sets, then add other donor
    # obstruction sets sharing the same classes to grow connected windows.
    for exp in [1.0]:
        by_weight /= np.maximum(1, by_size)**exp
    # Score the availability of promising residual donors, not only those
    # currently present in the incumbent whole layers.
    masks = [int(m) for m,_ in md.native_sets]
    seen, report = set(), Counter()
    start = time.monotonic()
    for t in range(args.trials):
        count = int(rng.integers(args.minimum, args.maximum+1))
        seed = int(rng.choice(len(masks), p=by_weight/by_weight.sum()))
        scope = masks[seed]
        for _ in range(18):
            n = scope.bit_count()
            if n >= count:
                break
            scores = []
            ids = rng.integers(0, len(masks), 160)
            for j in ids:
                m = masks[int(j)]
                k = (m & scope).bit_count()
                g = (m & ~scope).bit_count()
                if g and n+g <= count+3:
                    scores.append(((k+1)/(g+1)+0.02*float(by_weight[j])+rng.uniform(0, 0.3), m))
            if scores:
                scope |= max(scores)[1]
            else:
                scope |= 1<<int(rng.integers(md.width))
        if t % 40 == 39 and args.full:
            scope = m_all
        if scope in seen:
            continue
        seen.add(scope)
        gap, pool, q = md.bound(scope)
        if gap <= 0:
            report['count_cut'] += 1
            continue
        status, gain, out = md.solve(scope, q, args)
        report[status] += 1
        print(f'{t} width={scope.bit_count()} rows={pool} count_bound={gap} {status} gain={gain} elapsed={time.monotonic()-start:.1f}', flush=True)
        if gain > 0:
            x, frac, den, free, chosen = out
            np.savez_compressed(args.output, points=x, fraction_numerators=frac,
                                fraction_denominators=den, classes=free, choices=chosen)
            print('RECORD CANDIDATE', len(x)+len(frac), 'GAIN', gain, flush=True)
            break
    print(dict(report), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('model', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--trials', type=int, default=128)
    p.add_argument('--minimum', type=int, default=9)
    p.add_argument('--maximum', type=int, default=26)
    p.add_argument('--workers', type=int, default=2)
    p.add_argument('--seconds', type=float, default=4)
    p.add_argument('--seed', type=int, default=1)
    p.add_argument('--max-rows', type=int, default=3500)
    p.add_argument('--full', action='store_true')
    go(p.parse_args())
