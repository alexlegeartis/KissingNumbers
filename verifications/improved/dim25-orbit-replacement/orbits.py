"""Enumerate the six-orbit choices in this 25-dimensional search."""
from collections import Counter
import itertools
import argparse
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from leech import build

HERE = Path(__file__).resolve().parent


def choices(matrix, selected=(), candidates=None, degrees=()):
    if candidates is None:
        candidates = np.arange(len(matrix))
    if len(selected)==6:
        yield selected
        return
    for pos,u in enumerate(candidates):
        if len(candidates)-pos<6-len(selected):
            break
        links = matrix[u,list(selected)]
        after = np.r_[np.array(degrees,dtype=int)+links, links.sum()+matrix[u,u]]
        if after.max()>2:
            continue
        enlarged = selected+(int(u),)
        tail = candidates[pos+1:]
        extras = matrix[tail][:,list(enlarged)]
        viable = ((extras+after<=2).all(1)
                  & (extras.sum(1)+matrix[tail,tail]<=2))
        yield from choices(matrix,enlarged,tail[viable],after)


def reference(path, points, candidates, previous):
    expected = json.loads((HERE/'claims.json').read_text())['source_sha256']
    if sha256(path.read_bytes()).hexdigest()!=expected:
        raise ValueError('Ma witness hash')
    with np.load(path,allow_pickle=False) as data:
        raw = data['points']
        if not np.array_equal(data['metric'],np.eye(25)) or raw.shape!=(197600,25,4):
            raise ValueError('source shape or metric')
    raw = raw[raw[:,24,:].any(1)]
    rows = np.zeros(raw.shape[:2],dtype=object)
    for k in reversed(range(4)):
        rows = (rows<<62)+raw[:,:,k].astype(object)
    # At norm squared 32, select |height| > 2 and projection on a site > 24.
    norms = (rows*rows).sum(1)
    high = 8*rows[:,24]**2>norms
    rows = rows[high]
    norms = norms[high]
    hits = []
    for pos in range(0,len(rows),64):
        v = rows[pos:pos+64,:24] @ points.T.astype(object)
        i,j = np.where((v>0)&(v*v>18*norms[pos:pos+64,None]))
        hits.extend((int(candidates[k]),int(rows[pos+l,24]>0)) for l,k in zip(i,j))
    if sorted(hits)!=sorted((int(k),b) for k in previous for b in (0,1)):
        raise ValueError('unexpected split sites in source')
    print('Recovered the 66 reference sites from Ma and checked both signs.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,help='optional original d25.npz from Ma')
    args = parser.parse_args()
    with np.load(HERE/'layout.npz',allow_pickle=False) as data:
        z = dict(data)
    ell = build().astype(np.int16)
    shifts = z['dir2'][[0,552,838]].astype(np.int16)
    pool = np.flatnonzero(((ell@shifts.T)==[8,0,0]).all(1))
    candidates = pool[(ell[pool]@z['mid2'][552:].T).max(1)<=16]
    points = ell[candidates]
    if len(candidates)!=990:
        raise ValueError('candidate pool')
    index = {x.tobytes():k for k,x in enumerate(points)}
    turn = np.array([index[x.tobytes()] for x in points[:,z['p']]])
    cycles = np.stack([np.fromiter(itertools.islice(
        walk(i,turn),11),dtype=int) for i in range(len(points))])
    reps = np.unique(cycles.min(1))
    orbits = cycles[reps]
    if len(reps)!=90 or not np.array_equal(np.sort(orbits.ravel()),np.arange(990)):
        raise ValueError('orbit lengths')
    graph = (points@points.T==16)
    if not np.all(graph.sum(1)==100) or not np.array_equal(graph,graph[np.ix_(turn,turn)]):
        raise ValueError('contact graph')
    counts = graph[reps][:,orbits].sum(2)
    results = list(choices(counts))
    if args.source:
        reference(args.source,points,candidates,z['previous'])
    hist = Counter()
    seen = [False,False]
    for choice in results:
        deg = counts[np.ix_(choice,choice)].sum(1)
        hist[tuple(sorted(deg.tolist()))]+=1
        sites = np.sort(candidates[orbits[list(choice)]].ravel())
        for i,k in enumerate(['previous','split']):
            seen[i] |= np.array_equal(sites,np.sort(z[k]))
    if len(results)!=200 or not all(seen):
        raise ValueError('orbit enumeration')
    print('990 candidate sites in 90 orbits of size 11')
    print('Six-orbit sets of maximum induced degree at most two',len(results))
    for k,v in sorted(hist.items()):
        print('Degrees',*k,'sets',v)
    print('The enumeration includes the reference and new site sets.')


def walk(i,turn):
    while True:
        yield i
        i = turn[i]


if __name__=='__main__':
    main()
