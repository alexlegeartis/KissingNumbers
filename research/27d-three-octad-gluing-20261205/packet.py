"""Generate one complete 16-by-16 light-frame packet in exact coordinates."""
import argparse
from itertools import combinations, product
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from orbits import states


def make_options(plane=None):
    q=states('square')
    if plane is not None:
        return [r for r in q if set(r[0][4:6])==set(range(3))-{plane}]
    for abc in combinations(range(8),3):
        for shift in range(3):
            xyz=np.roll(np.arange(3),shift)
            rows=[]
            for i in range(3):
                j=(i+1)%3
                for u,v in product((-1,1),repeat=2):
                    rows.append((abc[i],abc[j],u,v,xyz[i],xyz[j],4*u,-4*v))
            q.append(rows)
    return q


def light_frames(data):
    roots,maps=[None]*3,[None]*3
    for chart in (2,1,0):
        i,j=[k for k in range(3) if k!=chart]
        W=data['centres'][chart]
        X,x=np.unique(W[:,data['trio'][i]],axis=0,return_inverse=True)
        Y,y=np.unique(W[:,data['trio'][j]],axis=0,return_inverse=True)
        graph=coo_matrix((np.ones(len(x)),(x,240+y)),shape=(480,480)).tocsr()
        n,labels=connected_components(graph,directed=False)
        assert n==15 and np.all(np.bincount(labels)==32)
        shift=np.arange(n)
        for k,r,l in ((i,X,labels[:240]),(j,Y,labels[240:])):
            if maps[k] is not None:
                assert np.array_equal(roots[k],r)
                for g in range(n):
                    a=np.unique(maps[k][l==g])
                    assert len(a)==1
                    shift[g]=a[0]
        for k,r,l in ((i,X,labels[:240]),(j,Y,labels[240:])):
            new=shift[l]
            if maps[k] is not None:
                assert np.array_equal(maps[k],new)
            roots[k],maps[k]=r,new
            for h in range(n):
                b=r[new==h]
                assert len(b)==16 and np.all(np.abs(b@b.T)%32==0)
    return [{p.tobytes():int(g) for p,g in zip(r,l)} for r,l in zip(roots,maps)]


def packet(data, chart, label, maps):
    I,J,K=np.roll(data['trio'],-chart,axis=0)
    W=data['centres'][chart]
    F=data['frames'][chart][:,:,I]
    a=np.array([maps[(chart+1)%3][r.tobytes()] for r in W[:,J]])
    b=np.array([maps[(chart+2)%3][r.tobytes()] for r in W[:,K]])
    assert np.array_equal(a,b)
    col=np.flatnonzero(a==label)
    assert len(col)==256
    X=W[col]
    x=np.unique(X[:,J],axis=0,return_inverse=True)[1]
    y=np.unique(X[:,K],axis=0,return_inverse=True)[1]
    order=np.argsort(x*16+y)
    X,G,A=X[order],F[col][order],col[order]
    assert np.array_equal(np.arange(256),(x*16+y)[order])
    return I,X,G,A


def menu(frames, options):
    bank=np.zeros((len(frames),len(options),12,16),dtype='i1')
    for i,f in enumerate(frames):
        for j,state in enumerate(options):
            for k,(a,b,u,v,x,y,p,q) in enumerate(state):
                bank[i,j,k,:8]=(u*f[a]+v*f[b])//2
                bank[i,j,k,8+x]=p
                bank[i,j,k,8+y]=q
    return bank


def midpoint_census(data,maps):
    all_bodies=[]
    signatures=set()
    for chart,I in enumerate(data['trio']):
        W=data['centres'][chart]
        F=data['frames'][chart]
        j,k=[i for i in range(3) if i!=chart]
        L=np.array([maps[j][v.tobytes()] for v in W[:,data['trio'][j]]])
        assert np.array_equal(L,[maps[k][v.tobytes()] for v in W[:,data['trio'][k]]])
        labels=[]
        for a,b in combinations(range(8),2):
            for u,v in product((-1,1),repeat=2):
                arm=(u*F[:,a]+v*F[:,b])//2
                h=np.array([maps[chart][x.tobytes()] for x in arm[:,I]])
                assert np.all(h!=L)
                labels.append(np.c_[L,h])
                all_bodies.append(W+arm)
        present,count=np.unique(np.concatenate(labels),axis=0,return_counts=True)
        assert len(present)==210 and (count==2048).all()
        signatures.update((chart,int(l),int(h)) for l,h in present)
    B=np.ascontiguousarray(np.concatenate(all_bodies),dtype='i2')
    assert len(np.unique(B.view('V48')))==len(B)==1290240
    print(len(signatures),'frame-label triples,',len(B),'distinct midpoint bodies',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--chart',type=int,default=0)
    parser.add_argument('--label',type=int,default=0)
    parser.add_argument('--plane',type=int,choices=(0,1,2))
    parser.add_argument('--avoid',nargs='*',type=int,default=[])
    parser.add_argument('--census',action='store_true')
    args=parser.parse_args()
    Z=np.load(args.stock)
    maps=light_frames(Z)
    if args.census:
        midpoint_census(Z,maps)
    I,W,F,labels=packet(Z,args.chart,args.label,maps)
    frame,assignment=np.unique(F.reshape(-1,64),axis=0,return_inverse=True)
    assert len(frame)==8
    O=make_options(args.plane)
    B=menu(frame.reshape(-1,8,8),O)
    length=np.array(list(map(len,O)),dtype='<i4')
    legal=np.ones(B.shape[:2],dtype='i1')
    for i,b in enumerate(B):
        for j,k in enumerate(length):
            if any(maps[args.chart][r.astype('i2').tobytes()] in args.avoid for r in b[j,:k,:8]):
                legal[i,j]=0
    assert np.all((B.reshape(-1,12,16).astype('i2')**2).sum(2).max(1)==64)
    with args.output.open('wb') as out:
        for x in (np.array([len(frame),len(O)],dtype='<i4'),assignment.astype('<i4'),
                  length,legal,B):
            out.write(x.tobytes())
    print('one packet',args.chart,args.label,'frames',len(frame),'local states',len(O),flush=True)


if __name__=='__main__':
    main()
