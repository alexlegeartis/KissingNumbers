"""Certify saturation of the equatorial octad of Takhanov's 27D construction.

Usage: OPENBLAS_NUM_THREADS=1 python verify_octad.py d27_coordinates.npz
Input is in k-nic/KissingNumbers/version1/certificates/data/. The proof uses integer arithmetic.
"""
import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np


def octad_frame(x):
    octad = [0, 2, 4, 5, 6, 10, 11, 23]
    pure = (x[:, sorted(set(range(27))-set(octad))] == 0).all(1)
    old = x[pure][:, octad]
    exterior = np.unique(x[~pure][:, octad], axis=0)
    assert len(old) == 112 and len(exterior) == 2145
    i, j = np.where(old @ old.T == 0)
    sums = old[i] + old[j]
    assert np.all(sums%2 == 0)
    heads = np.unique(sums//2, axis=0)
    frame = heads[(heads @ old.T == 64).sum(1) == 14]
    frame = frame[frame[np.arange(len(frame)), (frame != 0).argmax(1)] > 0]
    assert np.array_equal(frame @ frame.T, 64*np.eye(8, dtype=int))
    assert not np.any((exterior @ frame.T) % 8) and not np.any((old @ frame.T) % 8)
    old = old @ frame.T // 8
    exterior = exterior @ frame.T // 8
    assert len(np.unique(old,axis=0)) == 112
    assert np.all(np.sort(abs(old),axis=1) == [0]*6+[8]*2)
    # The signed coordinate-axis projections imply 0 <= t_i <= 1 in an orthant,
    # where t is the absolute-value vector in the rotated coordinates divided by 8.
    ext = set(map(tuple,exterior))
    assert all(tuple(row) in ext and tuple(-row) in ext for row in 8*np.eye(8,dtype=int))
    assert np.max(old @ exterior.T) <= 64
    return frame, exterior


def representatives(exterior):
    profiles = {}
    for signs in itertools.product((-1,1), repeat=8):
        rows = exterior * signs
        # This is a relaxation. In the nonnegative orthant we can keep only
        # nonnegative rows, also discarding constraints of norm at most sqrt(32).
        rows = rows[(rows >= 0).all(1) & ((rows*rows).sum(1) > 32)]
        rows = np.unique(rows,axis=0)
        rows = rows[(rows[:,None,:] >= rows[None,:,:]).all(2).sum(0) == 1]
        profiles[tuple(map(tuple,rows))] = rows
    reps = []
    base = np.array([9**i for i in range(8)])
    perms = np.array(list(itertools.permutations(range(8))),dtype=int)
    for rows in profiles.values():
        assert rows.max()<=8 and rows.min()>=0
        for target in reps:
            if len(rows) != len(target):
                continue
            possibilities = perms
            for i in range(8):
                candidates = np.all(np.sort(rows,axis=0) == np.sort(target[:,i])[:,None],axis=0)
                possibilities = possibilities[candidates[possibilities[:,i]]]
            key = np.sort(target @ base)
            if any(np.array_equal(np.sort(rows[:,p] @ base), key) for p in possibilities):
                break
        else:
            reps.append(rows)
    return len(profiles), reps


def sphere_vertices(rows):
    # P begins as the unit cube in an absolute-coordinate orthant. Vertices are
    # homogeneous integer coordinates (numerators followed by common denominator).
    # For each vertex, the mask lists every known defining inequality tight there.
    states = {point+(1,): sum(1 << (2*i+v) for i,v in enumerate(point))
              for point in itertools.product((0,1),repeat=8)}
    ordered = sorted((tuple(map(int,r)) for r in rows if np.count_nonzero(r)>1),key=lambda r:-sum(r))
    for t, row in enumerate(ordered,16):
        verts, active = list(states), list(states.values())
        size = len(verts)
        mask = 1 << t
        val = [sum(x*y for x,y in zip(row,v)) - 8*v[-1] for v in verts]
        positive = [i for i in range(size) if val[i]>0]
        negative = [i for i in range(size) if val[i]<0]
        updated = {v: (a|mask if f==0 else a) for v,a,f in zip(verts,active,val) if f<=0}
        if positive:
            tight = [0]*t
            for idx, bits in enumerate(active):
                while bits:
                    bit = bits & -bits
                    bits -= bit
                    tight[bit.bit_length()-1] |= 1 << idx
            for i in positive:
                for j in negative:
                    common = active[i] & active[j]
                    if common.bit_count() < 7:
                        continue
                    # The minimal face containing the endpoints is their edge
                    # exactly when no third vertex is tight on all common planes.
                    incident = (1 << size)-1
                    bits = common
                    while bits and incident.bit_count()>2:
                        bit = bits & -bits
                        bits -= bit
                        incident &= tight[bit.bit_length()-1]
                    if incident.bit_count() > 2:
                        continue
                    v = tuple(val[i]*b-val[j]*a for a,b in zip(verts[i],verts[j]))
                    divisor = math.gcd(*v)
                    v = tuple(a//divisor for a in v)
                    assert updated.get(v,common|mask) == common|mask
                    updated[v] = common|mask
        states = updated
    sphere = []
    for v in states:
        d = v[-1]
        delta = sum(x*x for x in v[:-1])-2*d*d
        assert delta<=0
        if delta==0:
            sphere.append(v)
    assert len(sphere)==28 and all(sorted(v[:-1]) == [0]*6+[v[-1]]*2 for v in sphere)
    # Strict convexity of the squared norm excludes every nonvertex of norm sqrt(2).
    return len(states)


def check(path):
    x = np.load(path)['points']
    assert x.shape==(210108,27) and np.all(np.sum(x.astype('i4')**2,axis=1)==128)
    frame, outside = octad_frame(x)
    profiles, reps = representatives(outside)
    assert (profiles,len(reps))==(64,5)
    counts = [sphere_vertices(r) for r in reps]
    return {'admissible_octad_points':112,'orthants':256,'distinct_relaxations':profiles,
            'permutation_classes':len(reps),'vertices_by_class':counts,
            'max_norm_vertices_in_each_orthant':28,'orthogonal_frame':frame.tolist()}


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('coordinates',type=Path)
    print(json.dumps(check(parser.parse_args().coordinates),indent=2))
