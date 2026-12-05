"""Verify the exact family of full mixed 24D auxiliary frames over the 27D pin."""
import argparse
from itertools import product
import json
from pathlib import Path
import numpy as np
from phase_geometry import source

HERE=Path(__file__).resolve().parent

def canonical(x):
    first=x[np.arange(len(x)),np.argmax(x!=0,axis=1)]
    return np.unique(np.where(first[:,None]<0,-x,x),axis=0)

def source_parts():
    _,x,m,b,t,e=source()
    choices=[];fixed=np.ones(len(x),bool)
    for k in range(3):
        v=np.zeros(3);v[k]=8
        pos=np.all(x[:,24:]==v,axis=1)
        neg=np.all(x[:,24:]==-v,axis=1)
        assert np.count_nonzero(pos)==np.count_nonzero(neg)==48
        assert np.array_equal(canonical(x[pos,:24]),canonical(x[neg,:24]))
        H=canonical(x[pos,:24])
        assert len(H)==24
        choices.append(H)
        fixed[pos|neg]=False
    return x,fixed,choices

def extract(a):
    x,fixed,old=source_parts()
    z=np.load(a.phases);b,t=z['body'].astype('f'),z['tail']
    options={}
    for k in range(3):
        H=np.load(a.catalogue/f'heads{k}.npz')
        switched=H['four_bodies'].astype('i2')
        assert np.all(switched%2==0)
        fields,inv=np.unique(switched.reshape(-1,24)//2,axis=0,return_inverse=True)
        allowed=np.zeros(len(fields),bool)
        for i in range(0,len(fields),256):
            allowed[i:i+256]=(np.abs(fields[i:i+256].astype('f')@b.T)<=64-8*np.abs(t[:,k])).all(1)
        good=allowed[inv.reshape(-1,4)].all(1)
        frames=[]
        for omit,Y in zip(H['four'][good],(switched//2)[good]):
            keep=np.ones(24,bool);keep[omit]=False
            frames.append(canonical(np.r_[H['base'][keep],Y]))
        options[f'axis{k}']=np.unique(np.stack([old[k]]+frames),axis=0)
        print(k,'distinct frames including the incumbent',len(options[f'axis{k}']))
    np.savez_compressed(a.data,**options)

def verify(a):
    x,fixed,old=source_parts()
    A=x[fixed]
    ext=np.ascontiguousarray(A[:,:24].astype('f').T)
    counts=[]
    coord=[]
    arrays=np.load(a.data)
    choices=[]
    check_rows=0
    for axis,orig in enumerate(old):
        O=arrays[f'axis{axis}'].astype('i8')
        assert O.shape[1:]==(24,24)
        assert len(np.unique(O,axis=0))==len(O)
        assert np.any(np.all(O==orig,axis=(1,2)))
        assert np.all(O@O.transpose(0,2,1)==64*np.eye(24,dtype='i8'))
        assert np.all([np.array_equal(canonical(y),y) for y in O])
        bodies, inv=np.unique(O.reshape(-1,24),axis=0,return_inverse=True)
        check_rows+=len(bodies)
        N=np.zeros(len(bodies),dtype='i8')
        for at in range(0,len(bodies),128):
            slab=slice(at,at+128)
            # Absolute products and partial sums <= sqrt(64*128).
            m=bodies[slab].astype('f')@ext
            h=8*A[:,24+axis]
            assert np.all(np.abs(m)+np.abs(h)<=64)
            for s,t in product((-1,1),repeat=2):
                N[slab]+=(s*m+t*h==64).sum(1)
        counts.append(N[inv.reshape(-1,24)].sum(1))
        choices.append([{tuple(u) for u in row} for row in O])
        coord.append(O)
    oldi=[int(np.flatnonzero(np.all(q==p,axis=(1,2)))[0]) for q,p in zip(coord,old)]
    n0=sum(counts[k][oldi[k]] for k in range(3))
    n0+=sum(8*len(choices[i][oldi[i]]&choices[j][oldi[j]]) for i,j in [(0,1),(0,2),(1,2)])
    delta=set();best=None;smallest=10**9
    for i,j,k in product(*map(lambda q: range(len(q)),choices)):
        dx=int(counts[0][i]+counts[1][j]+counts[2][k]-n0)
        dx+=8*(len(choices[0][i]&choices[1][j])+len(choices[0][i]&choices[2][k])+len(choices[1][j]&choices[2][k]))
        delta.add(dx)
        if dx<smallest:
            smallest=dx;best=(i,j,k)
    count=int(np.prod([len(q) for q in choices]))
    base_contacts=424420110
    stats=dict(count=210108,choices=[len(q) for q in choices],embedded_codes=count,
               exact_changed_body_checks=check_rows*len(A),
               contact_differences=sorted(delta),min_contacts_using_source_count=base_contacts+smallest,
               max_contacts_using_source_count=base_contacts+max(delta),min_contact_configuration=list(best))
    print(json.dumps(stats),flush=True)
    if a.export or a.full:
        pts=[A]
        for j,k in enumerate(best):
            t=np.zeros(3,dtype='i2');t[j]=8
            for u,v in product((-1,1),repeat=2):
                pts.append(np.c_[u*coord[j][k],np.tile(v*t,(24,1))])
        y=np.concatenate(pts).astype('i2')
        assert len(y)==210108 and np.all((y*y).sum(1)==128)
        if a.export:np.savez_compressed(a.export,points=y,squared_norm=128,inner_product_limit=64)
        if a.full:
            Y=y.astype('f');contacts=0
            for i in range(0,len(Y),380):
                m=Y[i:i+380]@Y[i:].T
                rs,cs=np.tril_indices(len(m))
                m[rs,cs]=0
                assert m.max()<=64
                contacts+=np.count_nonzero(m==64)
            assert contacts==base_contacts+smallest
            print(json.dumps(dict(full_pairs=len(y)*(len(y)-1)//2,contacts=int(contacts))),flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,default=HERE/'data/mixed_frames.npz')
    p.add_argument('--phases',type=Path);p.add_argument('--catalogue',type=Path)
    p.add_argument('--full',action='store_true');p.add_argument('--export',type=Path)
    a=p.parse_args()
    if a.catalogue:extract(a)
    verify(a)
if __name__=='__main__':main()
