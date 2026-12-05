"""Generate full sign orbits of square and directed triangle refills in three octads."""
import argparse
from itertools import combinations, permutations, product
from pathlib import Path
import numpy as np
from numba import njit


@njit
def safe(A, signs):
    for i in range(len(A)):
        for j in range(i,len(A)):
            for h in range(len(signs)):
                d=0
                for c in range(27):
                    d+=int(A[i,c])*int(A[j,c])*int(signs[h,c])
                if 64<d<128:
                    return False
    return True


def sign_group(G, k, maps, rng, mode, trio):
    bits=(1<<np.arange(24,dtype='i4'))
    if mode=='coordinate':
        index=(G[:,maps].sum(1)==0)
        basis=G[index]
    elif mode=='light':
        basis=G[~G[:,trio[0]].any(1)]
    else:
        basis=G[:1]
    pool=np.array([0],dtype='i4')
    legal={0}
    preferred=rng.permutation(basis.astype('i4')@bits)
    for z in np.r_[preferred,rng.permutation(G.astype('i4')@bits)]:
        if len(pool)>=1<<k:
            break
        if int(z) not in legal:
            pool=np.r_[pool,pool^z]
            legal.update(pool.tolist())
    assert len(pool)==1<<k
    signs=(pool[:,None]&bits)!=0
    if mode=='random':
        c=rng.integers(1,1<<k,size=3,dtype='i4')
        z=np.arange(len(pool),dtype='i4')[:,None]&c
        tail=np.unpackbits(np.ascontiguousarray(z).view('u1').reshape(len(pool),3,4),axis=2).sum(2)%2
    else:
        tail=signs[:,maps]
    A=1-2*np.c_[signs,tail].astype('i1')
    return pool,A


def inventory(Z, pool):
    centres,frames=Z['centres'],Z['frames']
    bits=(1<<np.arange(24,dtype='i4'))
    chosen=[]
    for k,W in enumerate(centres):
        masks=(W<0).astype('i4')@bits
        supp=(W!=0).astype('i4')@bits
        w=masks.copy()
        for p in range(0,len(W),80):
            w[p:p+80]=np.min((pool[None,:]&supp[p:p+80,None])^masks[p:p+80,None],axis=1)
        key=np.c_[abs(W),w].astype('i4')
        _,indices=np.unique(key,axis=0,return_index=True)
        for i in np.sort(indices):
            chosen.append((k,int(i),W[i],frames[k,i]))
    return chosen


def states(mode):
    rows=[]
    for a,b in combinations(range(8),2):
        for x,y in combinations(range(3),2):
            for f in (-1,1):
                t=[]
                for u,v in product((-1,1),repeat=2):
                    for z in (-1,1):
                        t.append((a,b,u,v,x,y,4*z,4*z*u*v*f))
                rows.append(t)
    if mode=='all':
        for abc in combinations(range(8),3):
            for xyz in permutations(range(3)):
                for d in (-1,1):
                    for signs in [(1,1,1),(-1,1,1),(1,-1,1),(1,1,-1)]:
                        t=[]
                        for i in range(3):
                            j=(i+d)%3
                            for u,v in product((-1,1),repeat=2):
                                t.append((abc[i],abc[j],u,v,xyz[i],xyz[j],
                                          4*u*signs[i],-4*v*signs[j]))
                        rows.append(t)
    return rows


@njit
def scan(W, F, S, H, length):
    good=[]
    for j in range(len(S)):
        m=length[j]
        Q=np.zeros((m,27),dtype=np.int16)
        for r in range(m):
            a,b,u,v,x,y,p,q = S[j,r]
            for k in range(24):
                Q[r,k]=W[k]+(u*F[a,k]+v*F[b,k])//2
            Q[r,24+x]=p
            Q[r,24+y]=q
        if safe(Q,H):
            good.append(j)
    return good


def generate(args):
    with np.load(args.stock) as Z:
        rng=np.random.default_rng(args.seed)
        trio=Z['trio']
        maps=np.array([rng.choice(x) for x in trio]) if args.marks is None else np.array(args.marks)
        pool,H=sign_group(Z['golay'],args.rank,maps,rng,args.group,trio)
        sites=inventory(Z,pool)
        rows=states(args.states)
        count=np.array(list(map(len,rows)),dtype='i2')
        encoded=np.zeros((len(rows),12,8),dtype='i2')
        for k,r in enumerate(rows):
            encoded[k,:len(r)]=r
        print('centres',np.bincount([r[0] for r in sites]).tolist(),
              'states per centre',len(rows),'marks',maps.tolist(),flush=True)
        source=[]; template=[]; root=[]; weight=[]; sizes=[]; seen=set()
        hist=np.zeros((3,2),dtype='i4')
        order=np.random.default_rng(args.seed+1).permutation(len(sites))
        for it in order:
            c,idx,w,f=sites[it]
            passing=scan(w,f,encoded,H,count)
            for j in passing:
                n=count[j]
                q=np.zeros((n,27),dtype='i2')
                r=[]
                for k,(a,b,u,v,x,y,p,g) in enumerate(rows[j]):
                    q[k,:24]=w+(u*f[a]+v*f[b])//2
                    q[k,24+x],q[k,24+y]=p,g
                    r.extend([w+u*f[a],w+v*f[b]])
                X=np.unique((H[:,None,:]*q[None,:,:]).reshape(-1,27),axis=0)
                label=X.tobytes()
                if label in seen:
                    continue
                seen.add(label)
                r=np.unique(r,axis=0)
                R=np.unique((H[:,None,:24]*r[None,:,:]).reshape(-1,24),axis=0)
                gain=len(X)-len(R)
                if gain<=0:
                    continue
                hist[c,int(n==12)]+=1
                source.append([c,idx,j])
                p=np.zeros((12,27),dtype='i2')
                p[:n]=q
                template.append(p)
                z=np.zeros((6,24),dtype='i2')
                z[:len(r)]=r
                root.append(z)
                weight.append(gain)
                sizes.append(len(X))
        print('individually exact positive modules by octad and shape',hist.tolist(),flush=True)
        if source:
            print('distinct gains',np.unique(weight,return_counts=True),flush=True)
        np.savez_compressed(args.output,source=source,prototype=template,owners=root,
                            count=count,marks=maps,sign=H,weight=weight,size=sizes)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--rank',type=int,default=8)
    p.add_argument('--states',choices=('square','all'),default='square')
    p.add_argument('--group',choices=('random','light','coordinate'),default='light')
    p.add_argument('--seed',type=int,default=23)
    p.add_argument('--marks',nargs=3,type=int)
    args=p.parse_args()
    generate(args)
