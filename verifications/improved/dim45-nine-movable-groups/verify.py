"""Verify the A3 construction of 7,672,846 points in dimension 45."""
import argparse
import ctypes
import importlib.util
import json
import subprocess
import tempfile
from itertools import product
from math import isqrt
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / 'dim45-three-new-shells'
spec = importlib.util.spec_from_file_location('d4', PREVIOUS / 'verify.py')
d4 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(d4)
old, UNIT, SCALE = d4.old, d4.UNIT, d4.SCALE
ORDER = [5, 22, 6, 21, 7, 20, 10, 11, 12, 13, 14, 15, 0, 2, 3, 4]
OUTER = (10, 11, 12)
INSERT = (13, 14, 15)
MIDDLE = (5, 6, 7)
D = 10**8
N = 987957
P = 418770
Q = 984474


def geometry():
    sec = np.load(old.SEC/'section.npz')
    b,n,g,res = (sec[k].astype(np.int64) for k in ('basis','normals','gram','residues'))
    assert not (b@g@n.T).any()
    metric = b@g@b.T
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
    # Inherit the P48m minimum and D4 affine counting identities.
    f = np.load(old.D4/'families.npz')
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

    rows = json.loads((HERE.parent / 'dim43-45-rebuilt-sections' / 'families45.json').read_text())
    rows += [(59,44,-2*SCALE,13), (186,48,0,13), (316,44,2*SCALE,13),
             (203,44,-2*SCALE,14), (222,48,0,14), (28,44,2*SCALE,14),
             (167,44,-2*SCALE,15), (294,48,0,15), (100,44,2*SCALE,15)]
    assert len(rows) == len(set((i,r) for i,r,h,j in rows)) == 70
    radii, families, tasks = {}, {}, {}
    for i,r,h,j in rows:
        assert 0 <= i < 324 and r > 0 and h % SCALE == 0
        z = h // SCALE
        assert radii.setdefault(j, r+z*z) == r+z*z
        assert (54*z-labels[i,3]) % 324 == 0
        tasks[10000+100*i+r] = res[i], r, pop(i,r)
        families.setdefault(j, []).append((i,r,z))
    assert radii == {**dict(enumerate([72,48,53,53,53,60,60,60,45,45,61,61,61,48,48,48])),
                     20:52, 21:52, 22:52}
    assert sum(k[2] for k in tasks.values()) == 7672846
    peaks = {}
    for j in families:
        for k in families:
            # For distinct anchors the squared body distance is at least d.
            # The next possible squared distance is larger by 24.
            products = []
            for i,r,z in families[j]:
                for l,s,t in families[k]:
                    d = difference(i,l)[1] if i != l else 72
                    assert (r+s-d) % 2 == 0
                    products.append((r+s-d)//2 + z*t)
            high = max(products)
            assert all((high-u)%12 == 0 for u in products)
            peaks[j,k] = high
    return metric, radii, families, tasks, peaks


def angle(j):
    # Upper bounds on angular displacement in units of 10^-5 radians.
    return 1497 if j in MIDDLE else 5605 if j in OUTER else 2173 if j in INSERT else 0


def safe(p, q, d):
    # cos(pi/3 + d/10^5) >= 1/2 - .8661 d/10^5 - (d/10^5)^2/4
    a = 2*10**10 - 346440*d - d*d
    assert a > 0
    return p <= 0 or (4*10**10*int(p))**2 <= int(q)*a*a


def plan(radii, peaks):
    direct = set()
    for (j,k),p in peaks.items():
        if j>k:
            continue
        d = angle(j)+angle(k)
        q = radii[j]*radii[k]
        if safe(p,q,d):
            continue
        assert safe(p-12,q,d)
        direct.add((j,k))
    pairs = [(5,22),(6,21),(7,20),(10,6),(10,7),(11,5),(11,7),(12,5),(12,6)]
    rest = [(10,11),(10,12),(11,12),(10,4),(11,3),(12,2),(10,22),(11,21),(12,20)]
    new = [(j,k) for j in OUTER for k in INSERT]
    core = [(j,0) for j in OUTER]
    same = [(j,j) for j in OUTER]
    assert direct == {tuple(sorted(v)) for v in pairs+rest+new+core+same}
    assert safe(32,61*72,1950) and safe(25,61*61,5605+4440)
    return pairs, rest, new


def recover(args, g, radii, families, tasks):
    todo = {10000+100*i+r: tasks[10000+100*i+r]
            for j in ORDER for i,r,z in families[j]}
    start = 0
    spans, offsets = {}, {}
    for j in ORDER:
        begin = start
        for i,r,z in families[j]:
            key = 10000+100*i+r
            stop = start+todo[key][2]
            offsets[key] = (start,stop,z)
            start = stop
        spans[j] = (begin,start)
    assert spans[10][0] == P and spans[13][0] == Q and spans[0][0] == N
    assert [spans[j][1]-spans[j][0] for j in ORDER] == [
        *([133272,6318]*3), *([188568]*3), *([1161]*3), 6656040, *([9072]*3)]
    x = np.zeros((start,48),np.int16)
    for key,body in old.shells(45,g,324,UNIT,todo,args):
        a,b,z = offsets[key]
        x[a:b,:44] = body
        x[a:b,44] = z
    assert -8000 <= x.min() <= x.max() <= 8000
    f = np.zeros_like(x[:N])
    for i in range(0,N,8192):
        j = min(i+8192,N)
        t = x[i:j,:44].astype(np.int64)@g
        assert not (t%324).any() and np.abs(t).max() <= 32400
        f[i:j,:44] = t//324
    f[:,44] = 27*x[:N,44]
    assert np.abs(f).max() <= 127 and UNIT == 27*324
    print('Recovered', len(x), 'anchors in the groups requiring direct checks', flush=True)
    return spans, x, f


def ptr(a):
    assert a.flags.c_contiguous
    return ctypes.c_void_p(a.ctypes.data)


def collect(lib, workers, a, b, peak):
    capacity = max(32768, len(a)*len(b)//300)
    while True:
        links = np.empty((capacity,2),np.int32)
        n = lib.collect(ptr(a),len(a),ptr(b),len(b),27*int(peak),capacity,ptr(links),workers)
        if n>=0:
            return links[:n]
        capacity *= 2


def contacts(lib,args,x,f,spans,peaks,pairs,folder):
    degree = np.zeros(Q-P,np.int32)
    for i,j in pairs:
        u,v = spans[i]
        a,b = spans[j]
        edges = collect(lib,args.workers,f[u:v],x[a:b],peaks[i,j])
        edges += np.array([u,a],np.int32)
        if i in OUTER and j in INSERT and peaks[i,j] == 28:
            degree += np.bincount(edges[:,0]-P,minlength=Q-P).astype(np.int32)
        np.save(folder/f'{i}-{j}',edges)
        print(f'{i} / {j}  {len(edges):,} contacts',flush=True)
    ids = np.flatnonzero(degree)
    ids = ids[np.argsort(-degree[ids],kind='stable')]+P
    assert len(ids)==360253
    return ids


def parts(folder):
    for k in range(88):
        yield folder/f'a{k:03}'


def cpu_core(lib,args,x,f,ids,spans,folder):
    a,b = spans[0]
    for k,path in enumerate(parts(folder)):
        u,v = 4096*k, min(len(ids),4096*(k+1))
        edges = collect(lib,args.workers,f[ids[u:v]],x[a:b],32)
        edges[:,0] += u
        edges.tofile(path)
        print(f'Core block {k+1}/88  {len(edges):,} pairs',flush=True)


def graph(folder,ids,spans,pairs,core=False):
    for i,j in pairs:
        yield i,j,np.load(folder/f'{i}-{j}.npy',mmap_mode='r')
    if core:
        for path in parts(folder):
            p = np.fromfile(path,dtype=np.int32).reshape(-1,2)
            p[:,0] = ids[p[:,0]]
            p[:,1] += spans[0][0]
            yield 10,0,p


def device_inputs(x,f,ids,spans,folder):
    # For each of the five central classes subtract its first row and
    # divide by 324. This preserves the comparison exactly and lets
    # the device multiply small integers.
    a,b = spans[0]
    form = f[ids].astype(np.int32)
    assert np.abs(form).max() < 128
    form.astype(np.int8).tofile(folder/'form45.bin')
    assert b-a == 6656040
    bounds = [0,21440,1264548,5391492,6634600,6656040]
    with (folder/'fixed45.bin').open('wb') as body, (folder/'bias45.bin').open('wb') as offsets:
        for i,j in zip(bounds,bounds[1:]):
            origin = x[a+i].astype(np.int32)
            rhs = 32*27-form@origin
            assert not (rhs%324).any()
            (rhs//324).astype(np.int32).tofile(offsets)
            for k in range(i,j,65536):
                block = x[a+k:a+min(k+65536,j)]-origin
                assert not (block%324).any() and np.abs(block//324).max()<128
                (block//324).astype(np.int8).tofile(body)


def cuda_core(x,f,ids,spans,folder):
    device_inputs(x,f,ids,spans,folder)
    subprocess.run(['nvcc','-O3','-arch=sm_86','-std=c++17',
                    str(HERE/'core.cu'),'-o',str(folder/'core')],check=True)
    subprocess.run([str(folder/'core')],cwd=folder,check=True)


def integer_rays(g,x,spans,radii,v):
    # v holds displacements in orthonormal coordinates.
    assert v.shape == (N,48) and np.isfinite(v).all() and np.abs(v).max()<1
    inv = np.linalg.inv(np.linalg.cholesky(g/UNIT))
    y = np.ascontiguousarray(x[:N,:45],dtype=np.int64)*D
    for j in (*MIDDLE,*OUTER,*INSERT):
        a,b = spans[j]
        change = v[a:b,:45].copy()
        change[:,:44] = change[:,:44] @ inv
        delta = np.rint(change*(D*np.sqrt(radii[j])))
        assert np.isfinite(delta).all() and np.abs(delta).max()<10**12
        y[a:b] += delta.astype(np.int64)
    return y


def bounds(x,g,y,spans,radii,ids):
    # Distinct unscaled anchors have norms UNIT * R.
    assert y.dtype==np.int64 and y.shape==(N,45) and np.abs(y).max()<=10**12
    assert np.abs(g).max()<=100 and UNIT==8748
    form = y.copy()
    form[:,:44] = y[:,:44]@g
    form[:,44] *= UNIT
    assert np.abs(form).max()<=10**13
    norms = np.empty(N,dtype=object)
    chord = np.empty(N,np.int64)
    high = []
    for j in ORDER[:12]:
        start,end = spans[j]
        if angle(j)==0:
            assert np.array_equal(y[start:end],D*x[start:end,:45].astype(np.int64))
        t = UNIT*radii[j]
        for a in range(start,end,16384):
            b = min(end,a+16384)
            z = form[a:b]
            q = (z.astype(object)*y[a:b]).sum(1)
            assert min(q)>0
            norms[a:b] = q
            # 45 * 8000 * 10^13 fits in signed 64 bits.
            dot = (z*x[a:b,:45]).sum(1).astype(object)
            assert min(dot)>0
            # A chord of (d-1)/10^5 implies an angle <= d/10^5 for d <= 5605.
            # Use 2 sin(a/2) >= a-a^3/24.
            def close(d):
                return (2*10**10*dot)**2 >= (2*10**10-max(d-1,0)**2)**2*t*q
            assert np.all(close(angle(j))), (j,a)
            if j in OUTER:
                chord[a:b] = close(1950)
                high.append(np.flatnonzero(~close(4440))+a)
    # Only the outer points incident with the inserted groups need
    # comparisons against the core. Others passed the 0.01950 test.
    chord[ids]=1
    assert chord[P:Q].all()
    roots = np.array([isqrt(t) for t in norms],np.int64)
    assert roots.max()<10**14
    limits = {}
    for j in (0,2):
        cut = np.zeros(N,np.int64)
        cut[P:Q] = [isqrt(UNIT*radii[j]*t) for t in norms[P:Q]]
        limits[radii[j]] = cut
    return form, roots, limits, np.concatenate(high)


def certify(lib,args,folder,g,radii,spans,x,f,ids,pairs,rest,new,y):
    forms,roots,limits,high = bounds(x,g,y,spans,radii,ids)
    print(f'Passed angular checks. {len(high)} outer points require same-group tests.',flush=True)
    total = bad = 0
    keep = np.ones(N,np.int32)

    def test(j,edges):
        nonlocal total,bad
        if not len(edges):
            return
        assert edges.dtype == np.int32 and len(edges)<2**31
        fail = np.zeros(len(edges),np.int32)
        if j in (0,2,3,4):
            failed = lib.fixed(ptr(edges),len(edges),ptr(forms),ptr(x),ptr(limits[radii[j]]),
                               ptr(keep),ptr(fail),args.workers)
        else:
            failed = lib.check(ptr(edges),len(edges),ptr(forms),ptr(y),ptr(roots),
                               ptr(keep),ptr(fail),args.workers)
        if failed:
            print('Failed',j,failed,edges[np.flatnonzero(fail)[:4]],flush=True)
        total += len(edges)
        bad += failed

    for j in OUTER:
        a,b = spans[j]
        q = high[(a<=high)&(high<b)].astype(np.int32)
        if len(q):
            near = collect(lib,args.workers,f[q],x[q],25)
            test(j,q[near[near[:,0]<near[:,1]]])
    for i,j,edges in graph(folder,ids,spans,pairs+new+rest):
        test(j,edges)
    print(f'Tested {total:,} noncentral pairs, {bad} failures',flush=True)
    for k,(i,j,edges) in enumerate(graph(folder,ids,spans,[],True)):
        test(j,edges)
        if k%16==15:
            print(f'Core blocks checked {k+1}/88',flush=True)
    print(f'Checked {total:,} pairs, {bad} failures',flush=True)
    assert bad==0
    return total


def setup_solver(lib,folder,spans,radii,peaks):
    # Reproducible order of the twelve lists used in the initial fit.
    for i,j in [(12,13),(10,14),(11,15),(22,5),(11,5),(12,5),
                (21,6),(10,6),(12,6),(20,7),(10,7),(11,7)]:
        c = ctypes.c_double(peaks[i,j]/np.sqrt(radii[i]*radii[j]))
        if i>=20:
            e = np.load(folder/f'{j}-{i}.npy')[:,::-1].copy()
            lib.assign(0,P,0,P,ptr(e),len(e),c)
        else:
            e = np.load(folder/f'{i}-{j}.npy')
            a,b = (Q,N) if j in INSERT else (0,P)
            lib.assign(P,Q,a,b,ptr(e),len(e),c)
    cap,wt = np.zeros(N),np.ones(N)
    cap[:P] = .01495
    cap[P:Q] = .056
    cap[Q:] = .0217
    wt[Q:] = .032
    for j in (20,21,22):
        wt[slice(*spans[j])] = 0
    return cap,wt


def neighbors(lib,args,folder,ids,spans,radii,peaks,rest,y,v):
    # The order in which the core intersections are found can vary
    # across devices. Sort the short list before projecting.
    lib.refresh()
    u = np.empty(y.shape,np.float32)
    for i in range(0,len(y),65536):
        j = min(i+65536,len(y))
        t = y[i:j].copy()
        if i<N:
            t[:min(j,N)-i] += v[i:min(j,N)]
        u[i:j] = t/np.linalg.norm(t,axis=1,keepdims=True)
    hits = {}
    for i,j,p in graph(folder,ids,spans,rest,True):
        take = np.empty(len(p),np.uint8)
        lib.screen(ptr(p),len(p),ptr(u),ptr(take),args.workers)
        hit = p[take.view(bool)]
        if len(hit):
            hits.setdefault((i,j),[]).append(hit)
    for (i,j),blocks in hits.items():
        e = np.concatenate(blocks)
        e = e[np.lexsort((e[:,1],e[:,0]))]
        c = ctypes.c_double(peaks[i,j]/np.sqrt(radii[i]*radii[j]))
        lib.addclose(P,Q,ptr(e),len(e),c,int(j in (0,2,3,4)))


def normalized(x,g):
    chol = np.linalg.cholesky(g/UNIT)
    y = np.zeros(x.shape)
    for i in range(0,len(x),65536):
        j = min(i+65536,len(x))
        y[i:j,:44] = x[i:j,:44]@chol
        y[i:j,44] = x[i:j,44]
        y[i:j] /= np.linalg.norm(y[i:j,:45].copy(),axis=1,keepdims=True)
    return y


def proposal(lib,args,folder,x,g,ids,spans,radii,peaks,rest):
    cap,wt = setup_solver(lib,folder,spans,radii,peaks)
    y = normalized(x,g)
    v = np.zeros((N,48))
    params = N,ptr(y),ptr(v),ptr(cap),ptr(wt),args.workers
    lib.fit(*params,542,40)
    for k,(steps,freq) in enumerate([(652,32),(292,24)]):
        neighbors(lib,args,folder,ids,spans,radii,peaks,rest,y,v)
        lib.polish(*params,steps,freq,k)
    return v


def compile_helpers(cxx,folder):
    binary = folder/'replay.so'
    subprocess.run([cxx,'-O3','-march=native','-std=c++17','-fopenmp','-fPIC','-shared',
                    str(HERE/'integer.cpp'),str(HERE/'proposal.cpp'),'-o',str(binary)],check=True)
    lib = ctypes.CDLL(str(binary))
    for name in ['assign','refresh','addclose','fit','polish','screen']:
        getattr(lib,name).restype = None
    return lib


def run(args,folder):
    lib = compile_helpers(args.cxx,folder)
    g,radii,families,tasks,peaks = geometry()
    pairs,rest,new = plan(radii,peaks)
    spans,x,f = recover(args,g,radii,families,tasks)
    ids = contacts(lib,args,x,f,spans,peaks,new+pairs+rest,folder)
    if args.cuda:
        cuda_core(x,f,ids,spans,folder)
    else:
        cpu_core(lib,args,x,f,ids,spans,folder)
    if args.rays:
        y = np.load(args.rays,allow_pickle=False)
        assert y.dtype==np.int64 and y.shape==(N,45)
        assert y.min()>=-10**12 and y.max()<=10**12
        y = np.ascontiguousarray(y)
    else:
        v = proposal(lib,args,folder,x,g,ids,spans,radii,peaks,rest)
        y = integer_rays(g,x,spans,radii,v)
    certify(lib,args,folder,g,radii,spans,x,f,ids,pairs,rest,new,y)
    if args.save:
        np.save(args.save,y)
    inserted = 3*1161
    refitted = 3*(133272+188568)
    n = sum(job[2] for job in tasks.values())
    assert json.loads((HERE/'claims.json').read_text()) == [
        dict(dimension=45,comparison=n-inserted,fixed=n-inserted-refitted,
             refitted=refitted,inserted=inserted,removed=0,gain=inserted,lower_bound=n)]
    print(f'45D verified {n:,} points (+{inserted:,})',flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--cache',help='Optional directory for reusable shell enumerations')
    parser.add_argument('--work',help='Parent directory for roughly 40 GB of temporary files')
    parser.add_argument('--cuda',action='store_true',help='Use nvcc and an sm_86 GPU for the core scan')
    parser.add_argument('--cxx',default='g++')
    parser.add_argument('--save',help='Write the certified integer rays to an .npy file')
    parser.add_argument('--rays',help='Check a previous export in place of the numerical optimizer')
    args = parser.parse_args()
    assert args.workers>0
    with tempfile.TemporaryDirectory(dir=args.work or Path.cwd()) as tmp:
        run(args,Path(tmp).resolve())
