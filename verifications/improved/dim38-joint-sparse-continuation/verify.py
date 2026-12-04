"""Exact replay of the dense, octad, star and root geometry in 38D."""

import argparse
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / 'research/carder/zenodo-24708014/A38_8_8_3106.txt'
SOURCE_SHA = '87d283be1c268136c64f1e28109bcce231328d91c38d0c97a9884311f2c3b1fe'
BASELINE = 662552
D = 38
GENERATOR = (22107734017,40657289218,44821725188,33731903496,63733579792,
             40410611744,58870480960,37175705728,26757562624,23359209984,
             63939019776,732710912,50480025600,43911241728,66115174400,14182383616)
PARENT_SWAPS = (
    ((1,11,12,19,24,25,33,34),(1,12,19,24,25,33,34,37)),
    ((0,4,15,29,30,33,34,36),(0,10,15,18,29,30,33,34)),
    ((9,11,12,14,18,21,24,34),(9,11,12,14,18,24,34,37)),
)


def mask(q): return sum(1 << j for j in q)


def dots(a,b): return sum(x*y for x,y in zip(a,b,strict=True))


def supports(remove,insert):
    raw=SOURCE.read_bytes(); assert sha256(raw).hexdigest()==SOURCE_SHA
    q=[tuple(map(int,s.split())) for s in raw.decode().strip().splitlines()]
    assert len(q)==3106 and all(len(set(r))==len(r)==8 and min(r)>=0 and max(r)<D for r in q)
    stock={mask(r) for r in q}
    for a,b in PARENT_SWAPS:
        stock.remove(mask(a)); assert mask(b) not in stock; stock.add(mask(b))
    for a in remove:stock.remove(a)
    for a in insert:assert a not in stock; stock.add(a)
    assert len(stock)==3106+len(insert)-len(remove)
    assert all(type(m) is int and 0<m<1<<D and m.bit_count()==8 for m in stock)
    out=[tuple(j for j in range(D) if m>>j&1) for m in stock]
    used=set()
    for t in out:
        x={mask(u) for u in combinations(t,5)}
        assert used.isdisjoint(x), 'two octads share at least five coordinates'
        used.update(x)
    return out


def dense():
    stock=[0]
    for g in GENERATOR:stock += [r^g for r in stock]
    assert len(set(stock))==65536 and all(0<=r<1<<36 for r in stock)
    a,b=144977367,2282006927
    labels=(0,a,b,a^b)
    d=tuple(min((r^u).bit_count() for r in (stock if u else stock[1:])) for u in labels)
    assert d==(10,8,8,6)
    # The two physical tail coordinates are these signs times 2 sqrt(2).
    tail=((1,1),(1,-1),(-1,1),(-1,-1))
    for i,j in product(range(4),repeat=2):assert 144-8*d[i^j]+8*dots(tail[i],tail[j])<=80
    # Dense-to-sparse absolute bounds are 24+8sqrt(2), 6+6sqrt(2),
    # and 8sqrt(2), respectively, for octads, stars and roots.
    # Square each and use sqrt(2)<3/2. All arithmetic here is integer.
    assert 4*(704+384*3//2)==160*32
    assert 4*(108+72*3//2)<160*8 and 4*128<160*8
    return 4*len(stock),d


def verify(witness):
    raw=witness.read_bytes(); w=json.loads(raw); assert w['dimension']==D
    o=supports(w['remove'],w['insert'])
    star=[]
    if 'stars' in w:
        for p in w['stars']:
            assert len(p)==D and sorted(map(abs,p))==[0]*(D-5)+[1,1,1,1,2]
            star.append(tuple(p))
    else:
        for c,*L in w['bank']:
            assert len(L)==4 and len(set((c,*L)))==5 and all(type(j) is int and 0<=j<D for j in (c,*L))
            for s in (-2,2):
                for phase in product((-1,1),repeat=4):
                    if phase.count(-1)%2:continue
                    r=[0]*D;r[c]=s
                    for j,t in zip(L,phase,strict=True):r[j]=t
                    star.append(tuple(r))
    assert len(star)==len(set(star)) and all(dots(x,x)==8 for x in star)
    ms=max((dots(x,y) for x,y in combinations(star,2)),default=0)
    mo=max((sum(abs(x[j]) for j in u) for x in star for u in o),default=0)
    assert ms<=4 and mo<=4, 'star or octad angle violation'
    lost=set()
    # A norm-eight signed root has exactly two nonzero entries of magnitude
    # two. Check their actual products, preserving both independent signs.
    for i,j in combinations(range(D),2):
        for a,b in product((-2,2),repeat=2):
            if any(a*x[i]+b*x[j]>4 for x in star):lost.add((i,j,a,b))
    # Every remaining root pair has product <=4. A root or a star against
    # an octad has product <=8 because octads use entries of magnitude two.
    roots=2*D*(D-1)-len(lost)
    count,d=dense(); octad_rows=128*len(o)
    total=count+octad_rows+len(star)+roots
    assert total==BASELINE+w['gain'] and total>BASELINE
    return dict(status='PASS',points=total,gain=total-BASELINE,dense=count,dense_distances=d,
                octad_rows=octad_rows,stars=len(star),roots=roots,removed_roots=len(lost),
                max_star_dot=ms,max_octad_star_load=mo,witness_sha256=sha256(raw).hexdigest())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--witness',type=Path,default=HERE/'witness.json')
    p.add_argument('--report',type=Path);a=p.parse_args()
    out=json.dumps(verify(a.witness),indent=2)+'\n'
    if a.report:a.report.write_text(out)
    print(out,end='')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
