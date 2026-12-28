"""Check how the integer directions fit the Leech shell and the 11-cycles."""
from collections import Counter
from math import gcd
from verify import HERE, dot, np, read_rows, require, build


def components(points):
    v = points.astype(np.int32)
    edges = v @ v.T == 16
    remaining = set(range(len(v)))
    sizes = Counter()
    while remaining:
        block = {remaining.pop()}
        frontier = list(block)
        while frontier:
            i = frontier.pop()
            for j in np.flatnonzero(edges[i]):
                if j in remaining:
                    remaining.remove(j)
                    block.add(j)
                    frontier.append(j)
        sizes[tuple(sorted(int(edges[i].sum()) for i in block))] += 1
    return sizes


def check():
    first, shell = read_rows()
    ell = build()
    with np.load(HERE / 'layout.npz', allow_pickle=False) as data:
        z = dict(data)
    p = z['p'].astype(int)
    require(np.array_equal(np.sort(p), np.arange(24)), 'permutation')
    t = np.arange(24)
    for _ in range(11):
        t = t[p]
    require(np.array_equal(t,np.arange(24)) and np.any(p!=t), 'order 11')
    sites = z['split']
    prev = z['previous']
    s = ell[sites].reshape(11,6,24)
    require(np.array_equal(s[:,:,p],np.roll(s,-1,axis=0)), 'split orbits')
    require(len(np.setdiff1d(sites,prev))==55, 'split changes')
    require(components(ell[prev])=={(1,1,2):22}, 'reference graph')
    require(components(ell[sites])=={(1,1,2):11, (2,2,2):11}, 'new graph')
    ends = np.stack((z['mid2']+z['dir2'],z['mid2']-z['dir2']),axis=1)
    require(ends.shape==(971,2,24) and not (ends%2).any(), 'circle endpoints')
    ends = (ends//2).reshape(-1,24)
    numbers = {row.tobytes():k for k,row in enumerate(ell)}
    end_ids = [numbers[row.tobytes()] for row in ends]
    bulk = np.load(HERE/'shell.npy',allow_pickle=False)
    require(np.array_equal(ell[bulk],shell[:,:24]), 'unchanged shell')
    ids = np.r_[end_ids,sites,z['guard'],bulk]
    require(np.array_equal(np.sort(ids),np.arange(len(ell))), 'shell partition')
    # Primitive rays make permutation checks literal.
    require(all(gcd(*row)==1 for row in first),'primitive rays')
    turn = p.tolist()+[24]
    def rotate(x):
        return [x[i] for i in turn]

    centers = ell[sites].tolist()
    for i, x in enumerate(first[:132]):
        products = [dot(x[:24],v) for v in centers]
        require(products.index(max(products)) == i//2, 'split association')
        require(x[24]*(-1)**i > 0 and rotate(x)==first[(i+12)%132], 'split pair')
    require(all(rotate(x)==x for x in first[132:136]), 'fixed directions')

    near = first[136:2017]
    anchors = ell[z['guard']].reshape(11,171,24)
    require(np.array_equal(anchors[:,:,p],np.roll(anchors,-1,axis=0)), 'shell orbits')
    changed = set()
    for i,x in enumerate(near):
        v = anchors[i//171,i%171].tolist()
        u = dot(x[:24],v)
        require(u>0 and 100*u*u > 96*32*dot(x,x), 'displaced shell row')
        if i%171 in z['lifted']:
            require(all(32*a==u*b for a,b in zip(x,v)), 'meridian')
        if rotate(x)!=near[(i+171)%len(near)]:
            changed.add(i%171)
    require(len(z['lifted'])==35 and len(changed)==20 and
            changed.issubset(z['lifted'].tolist()), 'broken rotational symmetry')
    bulk_ids = set(bulk.tolist())
    locks = 0
    for j in z['locks']:
        u = anchors[0,j]
        for k in range(1,6):
            w = u-anchors[k,j]
            if dot(w.tolist(),w.tolist())!=32:
                continue
            require(numbers[w.tobytes()] in bulk_ids and
                    numbers[(-w).tobytes()] in bulk_ids, 'shell supports')
            for x,v in ((near[j],w),(near[171*k+j],-w)):
                a = dot(x[:24],v.tolist())
                require(a>0 and a*a==8*dot(x,x), 'support equality')
            locks += 1

    # If x = t * (M + D cos(a), sqrt(12) sin(a)), then x . (2M) = 40t.
    zero = 0
    for i,x in enumerate(first[2017:]):
        c = z['mid2'][i//3].tolist()
        d = z['dir2'][i//3].tolist()
        require((dot(c,c),dot(c,d),dot(d,d))==(80,0,48), 'circle basis')
        scale = dot(x[:24],c)
        y = [80*v-scale*w for v,w in zip(x[:24],c)]
        require(scale>0 and dot(x,x)*40**2==32*scale**2 and
                48*dot(y,y)==dot(y,d)**2, 'circle membership')
        zero += int(x[24]==0)
    require(zero==22,'equatorial endpoints')
    print('The 196560 shell points partition into 192671 unchanged sites,')
    print('1881 displaced sites, 66 split sites and 1942 circle endpoints.')
    print('Replaced 55 of 66 split sites. The new graph has 11 paths and 11 triangles.')
    print('Lifted 35 orbits, with varying heights in 20 orbits.')
    print('Verified pairs of support equalities',locks)
    print('The 971 circles contain 2913 directions including 22 original endpoints.')


if __name__ == '__main__':
    check()
