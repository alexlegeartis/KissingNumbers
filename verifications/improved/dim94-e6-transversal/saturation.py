"""Necessary data for the no-addition lemma in the two prefix constructions."""
from itertools import product, combinations
from pathlib import Path
from math import prod
import e6

HERE = Path(__file__).resolve().parent


def prefix(a, b):
    return sum((x == y) - (x == (y ^ 4)) for x,y in zip(divmod(a,8),divmod(b,8)))


def check():
    H = [(r['color'], 8*r['prefix'][0]+r['prefix'][1], tuple(r['head'])) for r in e6.build()]
    D = []
    for line in (HERE.parent/'dim93-z8-split-d5-heads'/'witness.txt').read_text().splitlines():
        c,k,*v = map(int,line.split())
        D.append((c,k,tuple(v)))
    for n, data, size in [(93,D,40), (94,H,72)]:
        roots = [(c,p,x) for c,p,x in data if e6.dot(x,x)==8]
        assert len(roots)==len({x for _,_,x in roots})==size
        if n==93:
            assert all(sorted(map(abs,x))==[0,0,0,2,2] for _,_,x in roots)
        else:
            assert {x for _,_,x in roots} == e6.roots()
        used = {(c,p) for c,p,x in data}
        for c,p in set(product(range(3),range(64))) - used:
            row = [(q,x) for k,q,x in roots if k==c]
            assert any(x == e6.neg(y) and prefix(p,q)+prefix(p,r)<=0
                       for (q,x),(r,y) in combinations(row,2))
        print(f'{n}D  antipodal obstruction on all {192-len(used)} free prefix slots')

    # Matrix of the physical metric in (a,b,c,d,e,f) coordinates.
    w = (3,1,1,1,1,1)
    E = [tuple(x[j] for j in (0,2,3,5,6,7)) for _,_,x in H]
    for i,j in product(range(6),repeat=2):
        assert sum(x[i]*x[j] for x in E) == 96*(i==j)//w[i]
    for i,j,k,l in product(range(6),repeat=4):
        assert sum(x[i]*x[j]*x[k]*x[l] for x in E)*prod(w[t] for t in (i,j,k,l)) == (
            96*((i==j and k==l)*w[i]*w[k]+(i==k and j==l)*w[i]*w[j]+(i==l and j==k)*w[i]*w[j]))
    print('94D  second and fourth moment identities on all 36 and 1296 entries')


if __name__ == '__main__':
    check()
