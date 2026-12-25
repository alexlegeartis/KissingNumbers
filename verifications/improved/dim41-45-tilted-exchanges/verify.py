"""Exact replay of four exchanges. See README.md for the inherited results."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import argparse
import json
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
AFF = HERE.parent / 'dim41-43-affine-sections'
D4 = HERE.parent / 'dim44-d4-section'
SEC = HERE.parent / 'dim45-p48m-partial-section'
BASE = {41:1460070, 43:2921612, 44:4940964, 45:7656005}
DIGESTS = {
    'parent43.npz': '1e83dd22b0eb564f3bcab7f5757594a131c3d8c1773bab3b5cf14cfee17f9501',
    'parent44.json': 'de4981fe55450252d475ecee399d6593056e766670b29ae943076f7696740aa8',
    'parent45.json': '181ec2b163551a0607fe8d30711a3f9a19f7015cb40a3dc88cdb288238e6db69',
    'frame.txt': '2005779ef05a1fdf335b17bc51fb7ce761fcc3dbc3e0d063253c264fc65692c1'
}


def bounded(x, limit):
    assert x.dtype.kind == 'i' and -limit <= x.min() <= x.max() <= limit
    return x.astype(np.int64)


def le(x, n):
    return x <= 0 or x*x <= n


def shells(dim, g, modulus, unit, jobs, args):
    """Recover (residue, squared length, population) jobs. Accept no shortfall."""
    n = len(g)
    tag = {41:'40q', 43:'40p', 44:'44', 45:'45'}[dim]
    basis = bounded(np.load(HERE / f'basis{tag}.npy'), 10000)
    assert basis.shape == (n,n)
    ch = np.linalg.cholesky(basis @ g @ basis.T)
    diag = ch.diagonal()
    header = [str(n)] + [' '.join(map(str,[*row, v*v])) for row,v in zip(ch/diag,diag)]
    assert np.abs(g).max() < 1000
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'recover'
        folder = Path(args.cache)/str(dim)/'f' if args.cache else Path(tmp)
        folder.mkdir(parents=True,exist_ok=True)
        todo = [k for k in jobs if not (folder/str(k)).exists()]
        if todo:
            subprocess.run([args.cxx,'-O3','-march=native','-std=c++17',
                            str(HERE/'enumerate.cpp'),'-o',str(exe)],check=True)
            def generate(k):
                c,r,_ = jobs[k]
                offset = c @ np.linalg.inv(basis) / modulus @ (ch/diag)
                last = ' '.join(map(str,[k,r*unit/modulus**2,*offset]))
                subprocess.run([str(exe),str(folder)],text=True,check=True,
                               input='\n'.join(header+[last]))
            with ThreadPoolExecutor(args.workers) as pool:
                for _ in pool.map(generate,todo):
                    pass
        for k,(c,r,count) in jobs.items():
            raw = np.fromfile(folder/str(k),np.int16).reshape(-1,n)
            assert len(raw) >= count > 0
            packed = np.empty((len(raw),n),dtype=np.int16)
            used = 0
            for i in range(0,len(raw),32768):
                # Before the norm test all coefficients are bounded by 32767.
                v = (raw[i:i+32768] @ basis)*modulus + c
                assert np.abs(v).max() <= 32767
                v = v[((v @ g)*v).sum(1)==unit*r]
                assert np.all(v % modulus == c)
                packed[used:used+len(v)] = v
                used += len(v)
            assert used == count, (dim,k,used,count)
            # Sorting the literal coordinates also catches duplicate cache entries.
            keys = np.sort(packed[:used].view(f'V{2*n}').ravel())
            assert (keys[1:] != keys[:-1]).all()
            del keys,raw
            yield k,packed[:used]


def pairwise(a, g):
    p = a.astype(object) @ g @ a.astype(object).T
    q = p.diagonal()
    for i,x in enumerate(q):
        assert x > 0
        for j in range(i):
            assert le(2*p[i,j],x*q[j])
    return q


def maxima(p, x):
    # All partial sums fit, in any order.
    assert max(map(int,np.abs(p.astype(object)).sum(1)))*int(np.abs(x).max()) < 2**63
    return np.maximum.reduce([(p.astype(np.int64) @ part.T).max(1)
                              for part in np.array_split(x,1+len(x)//32768)])


def affine(dim, args):
    data = np.load(AFF/f'configuration_{dim}.npz')
    g, c, r, w = (data[key].astype(np.int64) for key in ('gram','residues','radii','populations'))
    patch = np.load(HERE/f'change{dim}.npz')
    a = bounded(patch['rays'],10**13)
    assert a.shape[1] == dim
    metric = np.zeros((dim,dim),dtype=np.int64)
    metric[:40,:40] = g
    metric[40:,40:] = np.eye(dim-40,dtype=np.int64)*(6 if dim==41 else 3)
    q = pairwise(a,metric)
    d = int(data['denominator'])
    if dim==41:
        assert np.all(data['heads'][:,:6]==0)
        assert np.array_equal(data['heads'][:,6],data['heads'][:,7])
        h = data['heads'][:,7:]
        removed = bounded(patch['remove'],127)
        group = bounded(patch['groups'],len(c)-1)
        assert group.min() >= 0 and group.shape == (len(removed),)
        assert w.sum()==1460064
        count = int(w.sum())-len(removed)
    else:
        new = np.load(HERE/'parent43.npz')
        h = new['heads']
        bodies = np.vstack((data['tiny_bodies'],new['additional_bodies'])).astype(object)
        pure = new['pure'].astype(object)
        tiny = new['tiny_heads'].astype(object)
        e = int(data['tiny_denominator'])
        old = np.vstack((np.column_stack((e*bodies,tiny)),
                         np.column_stack((np.zeros((len(pure),40),object),pure))))
        norms = ((old@metric)*old).sum(1)
        for i,row in enumerate(a.astype(object)@metric@old.T):
            assert all(le(2*v,q[i]*t) for v,t in zip(row,norms))
        count = int(w.sum())+len(old)
        assert count==BASE[43]
    jobs = {j:(c[j],int(r[j]),int(w[j])) for j in range(len(r))}
    for j,x in shells(dim,g,3,3,jobs,args):
        if dim==41:
            for v in removed[group==j]:
                match = (x==v).all(1)
                assert match.sum()==1
                x = x[~match]
        if len(x)==0:
            continue
        p = maxima(a[:,:40].astype(object)@g,x)
        hv = h[j].astype(object)
        m = 3*d*d*int(r[j])+hv@metric[40:,40:]@hv
        heads = a[:,40:].astype(object)@metric[40:,40:]@hv
        for i,y in enumerate(p):
            assert le(2*(d*int(y)+heads[i]),q[i]*m), (dim,j,i)
    return count+len(a)

def primitive(x):
    return x // gcd(*x)


def reject(x, y, g, scale=1):
    return primitive(x*(y@g@y) - scale*(x@g@y)*y)


def rotate(z, fixed, planes, g):
    # Directions normal to the reflecting planes, projected exactly off the
    # three inherited rays. No square roots occur in an orthogonal reflection.
    g = g.astype(object)
    basis = []
    for v in fixed.astype(object):
        for b in basis:
            v = reject(v,b,g)
        assert v@g@v > 0
        basis.append(v)
    a,b = planes.astype(object)
    for v in basis:
        a,b = reject(a,v,g),reject(b,v,g)
    den = (a@g@a)*(b@g@b)
    assert den > 0 and 40000*(den-(a@g@b)**2) < den
    return reject(reject(z.astype(object),a,g,2),b,g,2)


def long_test(z, g, x, norm):
    # Reduce the long exact linear form to an int64 part plus an
    # outward error on each entry, with exact fallback near equality.
    p = z.astype(object)@g
    q = p@z.astype(object)
    div = int(max(abs(p)))//10**11+1
    v = p//div
    assert q>0
    hi = int(maxima(v[None],x)[0])*div + len(g)*int(np.abs(x).max())*(div-1)
    if not le(2*hi,q*norm):
        cutoff = isqrt(q*norm)//2
        e = len(g)*int(np.abs(x).max())*(div-1)
        subset = x[(x@v.astype(np.int64)) > (cutoff-e)//div]
        assert all(le(2*y,q*norm) for y in subset.astype(object)@p)


def section44(args):
    p = np.load(D4/'ambient.npz')
    f = np.load(D4/'families.npz')
    g,n = p['gram'].astype(np.int64),p['normals'].astype(np.int64)
    rows = (HERE/'frame.txt').read_text().splitlines()
    b = np.array([list(map(int,x.split()[2:])) for x in rows if x.startswith('B ')])
    assert b.shape==(44,48) and not (b@g@n.T).any()
    metric = b@g@b.T
    assert abs(metric).max() < 1000
    # Generate the 324 possible body shifts from ambient basis vectors.
    m = np.vstack((b,n))
    inv = np.rint(324*np.linalg.inv(m)).astype(np.int64)
    assert np.array_equal(inv@m,324*np.eye(48,dtype=int))
    group = {tuple([0]*48)}
    for t in inv:
        if tuple(t%324) in group:
            continue
        old = np.array(list(group))
        k = 1
        while tuple((k*t)%324) not in group:
            group.update(map(tuple,(old+k*t)%324))
            k += 1
    residues = {a[44:]:np.array(a[:44]) for a in group}
    assert len(residues)==len(group)==324
    pops = {(tuple(l),int(r)//27):int(w) for l,r,w in
            zip(f['labels'],f['radii'],f['populations'])}
    w = json.loads((HERE/'parent44.json').read_text())
    jobs = {}
    for j,(l,r,h) in enumerate(w['families']):
        assert h==0
        jobs[j] = (residues[tuple(l)],r,pops.pop((tuple(l),r)))
    assert not pops
    core = 7
    assert jobs[core][1]==72
    # Prove a 0.49 cap between the core and all other original families.
    normal_metric = n@g@n.T
    adj = np.rint(324*np.linalg.inv(normal_metric)).astype(np.int64)
    assert np.array_equal(adj@normal_metric,324*np.eye(4,dtype=int))
    profiles = np.array(list(product(range(-4,5),repeat=4)),dtype=np.int64)
    costs = ((profiles@adj)*profiles).sum(1)
    label = w['families'][core][0]
    for j,(l,r,h) in enumerate(w['families']):
        if j==core:
            continue
        matched = np.all((profiles@adj+label-l)%324==0,axis=1)
        cost = int(costs[matched].min())
        assert cost <= 3*324 and cost%27==0
        assert (100*(r+cost//27))**2 <= 98**2*72*r
    fixed = np.array([a['ray'][:-1] for a in w['tilted']],dtype=np.int64)
    assert fixed.shape==(3,44) and all(a['ray'][-1]==0 for a in w['tilted'])
    patch = np.load(HERE/'change44.npz')
    z, = bounded(patch['rays'],10**14)
    rotated = rotate(z,fixed,bounded(patch['planes'],10**14),metric)
    pairwise(np.vstack((fixed,z)),metric)
    for j,x in shells(44,metric,324,8748,jobs,args):
        for a in [*fixed, rotated if j==core else z]:
            long_test(a,metric,x,8748*jobs[j][1])
    return sum(s[2] for s in jobs.values())+len(fixed)+1


def section45(args):
    sec = np.load(SEC/'section.npz')
    b,n,g,res = (sec[k].astype(np.int64) for k in ('basis','normals','gram','residues'))
    assert not (b@g@n.T).any()
    metric = b@g@b.T
    unit = 8748
    adj = np.rint(324*np.linalg.inv(n@g@n.T)).astype(np.int64)
    assert np.array_equal(adj@n@g@n.T,324*np.eye(4,dtype=int))
    profiles = np.array(list(product(range(-4,5),repeat=4)),dtype=np.int64)
    labels, ids = np.unique((profiles@adj)%324,axis=0,return_inverse=True)
    index = {tuple(c):i for i,c in enumerate(labels)}
    assert len(labels)==324 and not ((res@b+labels@n)%324).any()
    cost = np.full(324,10000)
    np.minimum.at(cost,ids.ravel(),((profiles@adj)*profiles).sum(1))
    assert cost.max()==972 and not (cost%27).any()
    low = 72-cost//27
    opposite = [index[tuple(-x%324)] for x in labels]
    _,orbit = np.unique(np.minimum(opposite,np.arange(324)),return_inverse=True)
    # Same P48m section and four calibration counts as the 45D parent.
    f = np.load(D4/'families.npz')
    v = sec['section_points']@g@n.T
    cal = [int(((v==(c if c[0]==3 else -c)).all(1)).sum()) for c in f['calibrations']]
    assert cal==[0,20,20,148]
    counts = f['affine_counts'].astype(object)@[1,*cal]

    def pop(i,r):
        delta = int(r-low[i])
        assert delta in (0,24)
        return int(counts[orbit[i]+(164 if delta else 0)])

    def difference(i,j):
        k = index[tuple((labels[i]-labels[j])%324)]
        d = int(low[k])
        return k, d if pop(k,d) else d+24

    w = json.loads((HERE/'parent45.json').read_text())
    scale = w['denominator']
    assert w['pure_head']==0
    families = []
    for label,r,h in w['families']:
        i = index[tuple(label)]
        m = scale**2*r+h*h
        assert m<=72*scale**2 and pop(i,r)>0
        for j,s,t,other in families:
            assert (i,r)!=(j,s)
            _,d = difference(i,j)
            assert le((r+s-d)*scale**2+2*h*t,m*other)
        families.append((i,r,h,m))
    parent = sum(pop(i,r) for i,r,_,_ in families)
    assert parent==7655895 and len(families)==56

    patch = np.load(HERE/'change45.npz')
    new = bounded(patch['rays'],10**14)
    removed = bounded(patch['remove'],32767)
    anchors = bounded(patch['anchors'],32767)
    assert len(removed)==len(np.unique(removed,axis=0))
    assert len(new)==len(anchors) and np.array_equal(anchors[5:],removed)
    assert np.all(removed%324==res[families[13][0]]) and families[13][1]==48
    new_anchors = [(index[(0,216,270,162)],44)]*5+[(families[13][0],48)]*len(removed)
    all_anchors = [(index[tuple(e['label'])],e['r'],np.array(e['anchor'],dtype=np.int64))
                   for e in w['tilted']]
    all_anchors += [(i,r,x) for (i,r),x in zip(new_anchors,anchors)]
    mat = np.zeros((45,45),dtype=np.int64)
    mat[:44,:44],mat[44,44] = metric,unit
    rays = np.vstack(([e['ray'] for e in w['tilted']],new))
    norms = pairwise(rays,mat)
    assert parent+len(w['tilted'])==BASE[45]
    jobs, tests = {}, {}
    for ray,(i,r,x),norm in zip(rays,all_anchors,norms):
        assert np.array_equal(x%324,res[i])
        xg = x@metric
        length = unit*r
        assert xg@x==length
        z,t = ray[:44].astype(object),int(ray[44])
        zg = z@metric
        a = zg@x
        rem = length*(zg@z)-a*a
        assert a>0 and rem>=0
        for j,(k,s,h,m) in enumerate(families):
            # For a moved point, its identical old body was deleted.
            # Every surviving vector of its old family differs by a
            # nonzero lattice vector, so the same bound applies.
            if (i,r)==(k,s):
                assert j==13 and np.any((removed==x).all(1))
            delta,d = difference(i,k)
            bound = unit*norm*m
            rad = rem*unit*s*length
            ceil = isqrt(rad)
            ceil += int(ceil*ceil<rad)
            def safe(distance):
                lhs = scale*(a*unit*(r+s-distance)+2*ceil)+2*length*unit*t*h
                return lhs <= length*isqrt(bound)
            if safe(d):
                continue
            assert safe(d+24)
            by_diff = d<s and s!=68
            key = 1000+delta*100+d if by_diff else j
            ix,radius = (delta,d) if by_diff else (k,s)
            jobs[key] = (res[ix],radius,pop(ix,radius))
            tests.setdefault(key,[]).append((j,x,xg,zg,r,s,d,by_diff,t,h,bound))
    for key,v in shells(45,metric,324,unit,jobs,args):
        for j,x,xg,zg,r,s,d,by_diff,t,h,bound in tests[key]:
            threshold = r-s+d if by_diff else r+s-d
            subset = v[2*(v@xg)==unit*threshold]
            if by_diff:
                subset = x-subset
            if j==13:
                for q in removed:
                    subset = subset[~(subset==q).all(1)]
            if len(subset):
                hi = int(maxima(zg[None],subset)[0])
                assert le(2*(scale*hi+unit*t*h),bound), (key,j)
    return parent+len(rays)-len(removed)


def main():
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions",type=int,nargs="*")
    parser.add_argument("--workers",type=int,default=3)
    parser.add_argument("--cxx",default="g++")
    parser.add_argument("--cache",help="Optional directory for enumeration candidates")
    args = parser.parse_args()
    assert args.workers>0
    for name,digest in DIGESTS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==digest
    rows = json.loads((HERE/'claims.json').read_text())
    assert [r['dimension'] for r in rows]==list(BASE)
    for dim in args.dimensions or list(BASE):
        assert dim in BASE
        print(f"Checking {dim}D",flush=True)
        if dim in (41,43):
            count = affine(dim,args)
        elif dim==44:
            count = section44(args)
        else:
            count = section45(args)
        r = next(r for r in rows if r['dimension']==dim)
        assert count==r['lower_bound']==r['retained']+r['added']
        assert r['comparison']==BASE[dim] and count-BASE[dim]==r['gain']>0
        assert len(np.load(HERE/f'change{dim}.npz')['rays'])==r['added']
        print(f"PASS {dim}D {count:,} (+{count-BASE[dim]})",flush=True)


if __name__=='__main__':
    main()
