"""Assemble all 45 packet grids and let each site choose its tail plane."""
import argparse
from pathlib import Path
import sys
import numpy as np
from packet import light_frames, make_options, packet

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'27d-joint-square-import-20261205'))
from menus import lines, menu


def local(state):
    return [int(state[0][0]),int(state[0][1])]


def want_tails(state, a, b):
    # Shared 4-slot ordering goes around the square, with opposite edges
    # at slots 0 and 2, and slots 1 and 3.
    labels=[(-1,-1),(-1,1),(1,1),(1,-1)]
    T=[]
    for u,v in labels:
        for i,j,x,y,r,s,p,q in state:
            if (i,j,x,y)==(a,b,u,v) or (i,j,x,y)==(b,a,v,u):
                t=np.zeros(3,dtype='i2')
                t[r]=p;t[s]=q
                T.append(t)
                break
    if len(T)!=4:
        return -1
    D=lines()
    L=(np.abs(np.array(T)@D.T)**2/(D*D).sum(1)).argmax(1)
    f=np.flatnonzero((menu('native')==L).all(1))
    return int(f[0]) if len(f)==1 else -1


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('run',type=Path)
    a=parser.parse_args()
    Z=np.load(a.stock)
    maps=light_frames(Z)
    n=3*3840
    S=np.full(n,-1,dtype='i2')
    P=np.zeros((n,4,24),dtype='i2')
    O=np.zeros((n,4),dtype='i4')
    W=np.zeros((n,24),dtype='i2')
    F=np.zeros((n,2,24),dtype='i2')
    stock={row.tobytes():i for i,row in enumerate(Z['shell'])}
    rng=np.random.default_rng(411)
    for g in range(45):
        chart,lab=divmod(g,15)
        I,X,F0,ix=packet(Z,chart,lab,maps)
        nodes=3840*chart+ix
        have=np.fromstring((a.run/f'g{g}.best').read_text(),sep=' ',dtype='i2')
        options=make_options()
        for i,j in enumerate(nodes):
            r=have[i]
            first=bool(chart==lab and chart<3)
            if first:
                path=a.run/f'a{chart}.best'
                chosen=np.fromstring(path.read_text(),sep=' ',dtype='i2')[i]
                if chosen>=0:
                    state=make_options(chart)[chosen]
                    m,k=local(state)
                    S[j]=want_tails(state,m,k)
                elif r>=0:
                    m,k=local(options[r])
                else:
                    m,k=sorted(rng.choice(8,2,replace=False))
            elif r>=0:
                m,k=local(options[r])
            else:
                m,k=sorted(rng.choice(8,2,replace=False))
            u,v=np.zeros(24,dtype='i2'),np.zeros(24,dtype='i2')
            u[I],v[I]=F0[i,m],F0[i,k]
            w=X[i]
            W[j],F[j,0],F[j,1]=w,u,v
            P[j]=[w+(q*u+s*v)//2 for q,s in [(-1,-1),(-1,1),(1,1),(1,-1)]]
            O[j]=[stock[z.tobytes()] for z in (w-u,w+u,w-v,w+v)]
    assert np.unique(O).size==4*n
    print('centres',n,'initial squares',int(np.count_nonzero(S>=0)),flush=True)
    (a.run/'start.txt').write_text(' '.join(map(str,S.tolist())))
    np.savez_compressed(a.run/'global.npz',body=P,owner=O,centre=W,arms=F)
    L=lines()
    M=menu('native')
    with (a.run/'global_menu.bin').open('wb') as out:
        for x in (np.array([n,len(M),0,0],dtype='<i4'),L.astype('i1'),M,O.astype('<i4'),
                  np.full(n,(1<<len(M))-1,dtype='<u8'),np.zeros((n,len(M),5),dtype='<u8')):
            out.write(x.tobytes())
    U=P.reshape(-1,24).astype('f')
    total=0
    records=np.dtype([('a','<i4'),('b','<i4'),('g','i1',(16,))])
    with (a.run/'global_pairs.bin').open('wb') as out:
        out.write(np.array([n],dtype='<i4').tobytes())
        for s in range(0,n,32):
            t=min(s+32,n)
            G=(U[4*s:4*t]@U.T).astype('i1').reshape(t-s,4,n,4).transpose(0,2,1,3)
            hot=G.max((2,3))>32
            hot &= np.arange(s,t)[:,None]<np.arange(n)
            i,j=np.where(hot)
            x=np.empty(len(i),dtype=records)
            x['a'],x['b'],x['g']=i+s,j,G[i,j].reshape(-1,16)
            out.write(x.tobytes())
            total+=len(i)
    print(total,'active square interfaces',flush=True)


if __name__=='__main__':
    main()
