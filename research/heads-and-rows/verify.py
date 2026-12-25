#!/usr/bin/env python3
"""Exact delta certificates over KissingNumbers 2e19e6ec44bdaf59193d0971c309221244b42fcf."""
import argparse
from collections import Counter
from math import comb
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
W = HERE / 'witness'
PINS = 'e62888a1249826e33e161f4043cf0bf49c32ef6277d0b051f9c1880ea7db2e28'
DATA = {}
if not __debug__:
    raise SystemExit('Run with assertions enabled.')


def read_inputs(root):
    manifest = (HERE / 'inputs.json').read_bytes()
    assert sha256(manifest).hexdigest() == PINS
    for name, digest in json.loads(manifest).items():
        data = (HERE / 'inputs' / name).read_bytes()
        assert sha256(data).hexdigest() == digest, name
        if root:
            assert (root / 'verifications/improved' / name).read_bytes() == data, name
        DATA[name] = data.decode()


def table(text):
    return [tuple(map(int, row.split())) for row in text.splitlines() if row.strip()]


def rows(name):
    return table(DATA[name])


def load(name):
    return json.loads(DATA[name])


def dot(a, b):
    assert len(a) == len(b)
    return sum(x*y for x, y in zip(a, b))


def mask(bits):
    return sum(1 << i for i in bits)


def indices(s):
    return [i for i in range(s.bit_length()) if s >> i & 1]


def frames():
    cube = list(product((-1, 1), repeat=4))
    axial = [tuple(2*s*(k == j) for k in range(4)) for j in range(4) for s in (-1, 1)]
    f = [[v for v in cube if v.count(-1) % 2 == i] for i in (0, 1)] + [axial]
    roots = [x for x in product(range(-1, 2), repeat=4) if dot(x,x) == 2]
    for g in f:
        assert len(set(g)) == 8 and all(dot(x,x) == 4 for x in g)
        assert all(dot(x,y) in (-4,0) for x,y in combinations(g,2))
    assert all(abs(dot(x,y)) == 2 for g,h in combinations(f,2) for x,y in product(g,h))
    assert max(dot(x,y) for x,y in product(cube+axial,roots)) == 2
    return f


def small_exceptions():
    # In a uniform four-row mode, three distinct frame tags match at most once.
    # Load every non-uniform exception, plus the surviving seven-row modes.
    mixed = []
    for _, s, k in rows('dim91-93-complementary-parity-steiner-append/witness.txt'):
        for flip in range(2):
            mixed.append({j: flip ^ (k >> t & 1) for t,j in enumerate(indices(s))})
    for a,e,o in rows('dim91-93-nonsteiner-triality-append/witness.txt'):
        mixed.append({j:t for t,m in enumerate((e,o,a)) for j in indices(m)})
    assert len(mixed) == 54 and all(len(m)==4 for m in mixed)
    pick = load('dim91-93-triality-matching-transfer/selection.json')
    f = load('dim91-93-flat-parity-extensions/flat_supports.json')
    flat = [{j: p >> j & 1 for j in indices(s)}
            for key in ('six','seven') for s,v in f[key] for p in (v,s^v)]
    seven = [flat[i] for i in pick['keep_old']]
    assert len(seven)==16 and all(len(m)==7 for m in seven)
    matching = rows('dim89-mixed-matching-rows/witness.txt')
    assert len(matching)==925 and len(pick['append_matching'])==916
    assert min(s.bit_count() for s,_ in matching)>=5
    tilted = rows('dim91-92-anisotropic-three-row/witness.txt')
    assert len(tilted)==17
    return mixed, seven, tilted


def triples(d, exceptions):
    h = d-88
    # In norm 16 the three body rows contribute 12 and a signed head contributes 4.
    F = frames()
    axes = [[v for v in g if next(x for x in v if x)>0] for g in F]
    body = [tuple(s[i]*t for i,u in enumerate((a,b,a^b)) for t in axes[i][u])
            for a,b in product(range(4),repeat=2) for s in product((-1,1),repeat=3)]
    assert len(body)==128 and all(dot(v,v)==12 for v in body)
    assert max(dot(x,y) for x,y in combinations(body,2)) + 4 == 8
    # Old dense head norm <= sqrt(8). For the 93D long head use its two entries.
    assert (12+6)**2 <= 4*88 and 4*8 < 6**2
    assert 2*28**2 < (5*8)**2 and 5*(12+8)**2 <= 4*636
    # Golay, ordinary D4, matching, uniform triality, pure poles / roots.
    assert 12**2 <= 4*80 and 2**2 <= 4*2 and 8*3**2 <= 4*4*5
    assert 2*(3+1)==8 and 4*4 == 16
    mixed, seven, tilted = exceptions
    heads = [(1,),(-1,)] if h==1 else [x for x in product((-1,0,1),repeat=h) if dot(x,x)==2]
    # The physical head is 2*x for h=1, sqrt(2)*x otherwise.
    gram = {(x,y):(2 if h==1 else 1)*dot(x,y) for x in heads for y in heads}
    assert max(gram[x,y] for x,y in combinations(heads,2)) <= 1
    modes = []
    for record in table((W / f'triples{h}.txt').read_text()):
        x = record[:5]
        assert len(record)==8 and not any(x[h:]) and x[:h] in heads
        a,b,c = record[5:]
        assert len({a,b,c})==3 and 0<=min(a,b,c)<=max(a,b,c)<22
        v = {a:0,b:1,c:2}
        if d!=89:
            for m in mixed+seven:
                z = sum(1+(v[i]==m[i]) for i in v if i in m)
                assert z*z <= 4*len(m)
            for m in tilted:
                z = sum(m[i+6]*(1+(v[m[i]]==m[i+3])) for i in range(3) if m[i] in v)
                assert z*z <= 36
        modes.append((x[:h],mask(v),a,b,c))
    for (x,u,a,b,c),(y,v,i,j,k) in combinations(modes,2):
        # Half of the maximum raw scalar product. Head sign is essential.
        assert gram[x,y]+(u&v).bit_count()+(a==i)+(b==j)+(c==k) <= 4
    # Pure D_h heads are new for h=3,4. The h=5 pure heads already exist.
    pure = len(heads) if h in (3,4) else 0
    assert 4*8<=88   # pure head against every short dense point
    removed = 0
    if d==93:
        stock = load('dim93-z8-split-d5-heads/claims.json')
        long = load('dim93-z8-long-radius-shell/claims.json')
        assert stock['new_head_incident_roots']==long['retained_roots']==1800
        removed = 88*5*4
        assert removed+len(heads)==1800
    return dict(triples=len(modes),per_triple=len(body),pure_added=pure,
                added=len(modes)*len(body)+pure,removed=removed)


def bch(d):
    lengths = [2 if d==94 else 4]+[4]*5
    start = [sum(lengths[:j])+(96-d) for j in range(6)]
    def xor(q):
        a,b,c,e,f,g = q
        return a^b^c^e^f^g
    plain = {mask(start[j]+v for j,v in enumerate(q))
             for q in product(*map(range,lengths)) if not xor(q)}
    paired = set()
    for sides in product(range(2),repeat=3):
        slots = [2*(j//2)+sides[j//2] for j in range(6)]
        for p in product(*(range(lengths[g]//2) for g in slots)):
            if not xor(p):
                paired.add(mask(start[g]+(i%2)*(lengths[g]//2)+p[i]
                                for i,g in enumerate(slots)))
    assert not plain & paired
    assert (len(plain),len(paired)) == ((512,160) if d==94 else (1024,256))
    return plain|paired


def old_modes(d):
    if d==94:
        t = rows('dim94-95-mixed-triality/witness.txt')
        t += [v[:3] for v in rows('dim94-96-post-rs-partial-fibres/witness94_95.txt')]
        matching = [m for m,_ in rows('dim94-95-matching-row-append/witness.txt')]
        assert len(matching)==85
    else:
        folder = 'dim96-mixed-triality-six-rows/'
        t = rows(folder+'witness.txt')+rows(folder+'witness_extra.txt')
        for name in ('affine-phase-projections','partial-triality-fibres'):
            t += [v[:3] for v in rows(f'dim96-{name}/witness.txt')]
        matching = []
    for s,p in rows(f'dim94-96-hexary-parity-packing/best6_{d}.txt'):
        e,o = p<<(96-d), (s^p)<<(96-d)
        t.extend([(0,e,o),(0,o,e)])
    assert len(set(t))==len(t)==(925 if d==94 else 1771)
    return t, matching


def axis_code():
    # The unrestricted leading coefficient gives a fifth head letter.
    # One extra word uses the sixth. Ordinary modes retain four letters.
    code = []
    for a,b,c,d in product(range(5),repeat=4):
        z = [(a+b*i+c*i*i+d*i**3)%5 for i in range(5)]
        if min(z[:4])>0 and z[4]!=4:
            code.append(tuple([x-1 for x in z[:4]]+[z[4],d]))
    code.append((3,3,3,3,3,5))
    assert all(sum(i!=j for i,j in zip(x,y))>=3 for x,y in combinations(code,2))
    signs = [s for s in product((-1,1),repeat=6) if s.count(-1)%2==0]
    assert len(signs)==32 and max(dot(x,y) for x,y in combinations(signs,2))<=2
    assert 4*3<=12
    sizes = sum(x[-1]<4 for x in code),len(code)
    assert sizes==(164,206)
    return tuple(s*len(signs) for s in sizes)


def check_heads():
    # Physical slots 88..93 enumerate the six RS-eligible head positions.
    # In 94D reorder within the last RS group, and in 95D skip the exceptional axis.
    for d in (94,95):
        if d==94:
            records = load('dim94-95-e6-e7-head-exchange/gram_dominated68/candidate.json')['selected']
        else:
            records = load('dim95-e7-108-heads/heads.json')
        assert len(records)==(68 if d==94 else 108)
        for t in records:
            h = t['head']
            assert dot(h,h)==8
            if d==94:
                assert h[1]==h[4]==-h[0] and 3*h[0]**2<=4
                coords = [h[j] for j in (2,3,5,6,7)]
            else:
                assert h[4]==-h[0]
                coords = [h[j] for j in (1,2,3,5,6,7)]
            assert sum(map(abs,coords[:4]))<=4 and max(map(abs,coords))<=2


def large(d):
    # Use d=94 for the common 94D/95D witness. All row masks are physical.
    old, matching = old_modes(d)
    plain, extended = axis_code()
    flat = bch(d)
    def group(c):
        return (c+(96-d))//16
    def row(c):
        return 24 if d==94 and c>=88 else c//4+(96-d)
    groups = [set(row(c) for c in range(d) if group(c)==g) for g in range(6)]
    assert [sum(group(i)==g for i in range(d)) for g in range(6)] == [16-(96-d)]+[16]*5
    def valid(t, stop):
        a,e,o = t
        assert min(t)>=0 and not (a&e or a&o or e&o)
        s = a|e|o
        assert s.bit_count()==6 and s<1<<stop and s % (1<<(96-d))==0
        return s
    def overlaps(t):
        a,e,o = t
        return (a|e|o,a,e,o)
    def cap(s,a,e,o,stock):
        for u,b,f,p in stock:
            assert (s&u).bit_count()+((a&b)|(e&f)|(o&p)).bit_count()<=6
    stock = []
    for t in old:
        valid(t,24)
        stock.append(overlaps(t))
    modes = table((W / f'modes{d}.txt').read_text())
    big = 0
    for t in modes:
        a,e,o = t
        s = valid(t,25 if d==94 else 24)
        cap(s,a,e,o,stock)
        stock.append(overlaps(t))
        big += a>>24
        # The old BCH packets admit either flat parity independently here.
        for b in flat:
            assert (s&b).bit_count()+((e|o)&b).bit_count()<=6
        for b in matching:
            assert (s&b).bit_count()**2<=3*b.bit_count()
        # Each amplitude-four RS support uses at most one site per group.
        w = sum(max(2 if a>>j&1 else (s>>j&1) for j in g) for g in groups)
        assert 4*w<=24
    # A body frame vs dense or doubled D4 costs <=4, also true in the head.
    assert 4*6==24 and 4*24**2==24*96
    # Remove all roots on pairs inside one group. In 95D keep all roots
    # through the exceptional coordinate: our maximum other entry is two.
    assert 2**2*48<=24**2
    roots = 4*sum(comb(sum(group(c)==g for c in range(d)),2)
                  for g in range(6))
    # Recount the six-site layer from raw, increasing, unsigned byte tuples.
    raw = (W / f'sites{d}.bin').read_bytes()
    assert len(raw)%6==0
    occupied = set()
    profiles = set()
    for i in range(0,len(raw),6):
        p = raw[i:i+6]
        assert list(p)==sorted(set(p)) and p[-1]<d
        assert len(set(map(group,p)))<=3
        for q in combinations(p,4):
            assert q not in occupied
            occupied.add(q)
        # One axial contribution per occupied row. For a flat head only
        # the first four sites enter. A matching row can use at most two.
        mult = Counter(map(row,p))
        u = mask(mult)
        v = tuple(mask(j for j,k in mult.items() if k>=r) for r in range(1,5))
        if d==94:
            k = sum(88<=c<92 for c in p)
            v = tuple((w&((1<<24)-1)) | ((r<k)<<24) for r,w in enumerate(v))
        profiles.add((u,*v))
    assert len(occupied)==15*(len(raw)//6)
    # A flat BCH vector and an old long point of magnitude <=2 are
    # automatically safe, since our l1 norm is 12. RS meets <=3 sites.
    assert 2*6<=12 and 2*2*6<=24 and 4*2*3<=24
    bounds = {(a,e|o) for _,a,e,o in stock}
    for u,v,w,x,y in profiles:
        for a,f in bounds:
            assert (2*(u&a).bit_count()+(v&f).bit_count()+(w&f).bit_count()
                    +(x&f).bit_count()+(y&f).bit_count()<=6)
        for b in matching:
            assert ((v&b).bit_count()+(w&b).bit_count())**2 <= 3*b.bit_count()
    size = len(raw)//6
    return dict(ordinary_modes=len(modes)-big,extended_modes=big,sites=size,
                added=(len(modes)-big)*plain+big*extended+size*32,removed=roots)


def solve():
    baseline = {x['dimension']:x['lower_bound'] for x in
                load('dim89-96-rs-axis-code-repack/claims.json')['claims'] if x['dimension']==89}
    for x in load('dim91-92-anisotropic-three-row/claims.json')['claims']:
        baseline[x['dimension']] = x['lower_bound']
    baseline[93] = load('dim93-anisotropic-three-row-transfer/claims.json')['lower_bound']
    before = {x['dimension']:x['lower_bound'] for x in
              load('dim94-95-mixed-tetrad-axis-sign-fibres/claims.json')['claims']}
    before[96] = load('dim96-mixed-tetrad-row-alphabet-repack/claims.json')['lower_bound']
    for d in (94,95):
        rec = load('dim94-95-concentrated-six-coordinate-supports/claims.json')
        assert before[d]==rec['previous_lower_bounds'][str(d)]
        baseline[d] = rec['lower_bounds'][str(d)]
        assert baseline[d]==before[d]+3624*32-358*4
    rec = load('dim96-concentrated-six-coordinate-supports/claims.json')
    baseline[96] = rec['lower_bound']
    assert baseline[96]==before[96]+29429*32-720*4
    check_heads()
    exceptions = small_exceptions()
    out = []
    for d in sorted(baseline):
        if d<94:
            change = triples(d,exceptions)
        elif d!=95:
            change = large(d)
        base = before.get(d,baseline[d])
        total = base + change['added'] - change['removed']
        assert total>baseline[d]
        out.append(dict(dimension=d,comparison=baseline[d],base=base,**change,
                        lower_bound=total,gain=total-baseline[d]))
    return out


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo',type=Path,help='also compare fixtures to a local KissingNumbers checkout')
    args = parser.parse_args()
    read_inputs(args.repo)
    results = solve()
    from qr90.run import replay
    results.insert(1, replay(args.repo))
    assert results == json.loads((HERE/'claims.json').read_text())
    for r in results:
        print(f"{r['dimension']}D  {r['comparison']:,} -> {r['lower_bound']:,}  (+{r['gain']:,})")
    print('PASS: changed layers and counts. Predecessor geometry is inherited.')
