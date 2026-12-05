"""Recover the 135-frame interaction graph and an exact cover of weak cliques."""
import argparse
from collections import Counter
import json
from pathlib import Path
import numpy as np


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--phase',type=Path);a=p.parse_args()
    D=np.load(a.stock);X=D['centre'];F=D['frames'];ff=np.array([v[np.lexsort(v.T[::-1])] for v in F])
    _,I,V=np.unique(ff,axis=0,return_inverse=True,return_counts=True);I=I.ravel();assert len(V)==135 and (V==16).all()
    order=np.argsort(I);xx=X[order].astype('i4');g=(xx@xx.T).reshape(135,16,135,16)
    Q=g.max(axis=(1,3));assert (Q==np.abs(g).max(axis=(1,3))).all()
    strong=Q==48;N=strong.astype('i4');common=N@N;S=~strong;np.fill_diagonal(S,False)
    n=len(X)//16;mask=(1<<n)-1
    neighbors=[sum(1<<int(i) for i in np.flatnonzero(row)) for row in S]
    cliques=[];allmax=Counter()
    def letters(x):
        while x:
            j=(x&-x);yield j.bit_length()-1;x^=j
    def maximal(c,left,used):
        if not (left|used):cliques.append(c) if c.bit_count()==15 else None;allmax[c.bit_count()]+=1;return
        pivot=max(letters(left|used),key=lambda j:(neighbors[j]&left).bit_count())
        step=left&~neighbors[pivot]
        for b in letters(step):
            v=1<<b;nb=neighbors[b];maximal(c|v,left&nb,used&nb);left^=v;used|=v
    maximal(0,mask,0)
    cover=[[] for _ in range(n)]
    for c in cliques:
        for i in letters(c):cover[i].append(c)
    seen=set()
    def solve(left):
        if not left:return []
        if left in seen:return None
        seen.add(left)
        opts=min(([c for c in cover[i] if left&c==c] for i in letters(left)),key=len)
        for c in opts:
            ans=solve(left^c)
            if ans is not None:return [c,*ans]
        return None
    result=solve(mask);parts=[list(letters(c)) for c in result] if result is not None else []
    if len(parts):assert sorted(sum(parts,[]))==list(range(n)) and all((Q[np.ix_(c,c)]==32).sum()==210 for c in parts)
    result=dict(classes=n,per_class=16,strong_degree=Counter(strong.sum(1).tolist()),
        adjacent_common=Counter(common[strong].tolist()),nonadjacent_common=Counter(common[S].tolist()),maximal_weak_cliques=allmax,
        cover_size=len(parts),cover_probes=len(seen))
    if a.phase:
        z=np.load(a.phase);G=z['phase'] if 'phase' in z.files else z['orbit'];idx={tuple(x):j for j,x in enumerate(X)};done=set();c=Counter()
        for i,x in enumerate(X):
            if i in done:continue
            orbit={idx[tuple(h*x)] for h in G[:,D['I']]};done.update(orbit)
            c[f'{np.count_nonzero(x)}_support_{len(orbit)}_sites']+=1
        assert len(done)==len(X);result['phase_orbits']=c
    print(json.dumps(result),flush=True);np.savez_compressed(a.output,classes=order.reshape(n,16),maximum=Q,cover=parts)


if __name__=='__main__':main()
