"""Price finite exact tail menus against fixed octagons and optional auxiliaries."""
import argparse
from itertools import product
from pathlib import Path
import numpy as np


def lines():
    return np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1],
                     [1, 1, 0], [1, -1, 0], [1, 0, 1],
                     [1, 0, -1], [0, 1, 1], [0, 1, -1]], dtype='i2')


def menu(palette):
    L = lines()
    T = L @ L.T
    states = [(a,b,a,b) for a,b in product(range(len(L)),repeat=2) if T[a,b]==0]
    states = sorted(states, key=lambda a: (min(a) < 3, a))
    if palette == 'native':
        states = states[:6]
    if palette == 'split':
        more = [(a,b,a,c) for a,b,c in product(range(len(L)),repeat=3)
                if a >= 3 and b != c and T[a,b]==T[a,c]==0]
        states += more
        states += [s[1:]+s[:1] for s in more]
    return np.array(states, dtype='i1')


def angles(x, y, body):
    """True for an exact conflict of an antipodal tail pair with a literal ray."""
    x = x.astype('i8')
    y = y.astype('i8')
    gap = 64 - body
    p = x @ y.T
    return (gap < 0) | (32*p*p > gap*gap*np.sum(x*x,axis=1)[:,None])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('palette', choices=('native','mixed','split'))
    a = parser.parse_args()
    X = np.load(a.folder/'cycles.npz')
    q = X['body']
    f,g = X['fixed_body'],X['fixed_tail']
    H = X['aux']
    L = lines()
    S = menu(a.palette)
    assert len(S)<=64
    F = np.flatnonzero((H[:,:24]==0).all(1))
    print(len(q),'cycles',len(S),'states',len(F),'poles',flush=True)
    loc = np.array([np.argmax(np.abs(row @ L.T)**2 / (L*L).sum(1)) for row in X['oldtails'].reshape(-1,3)]).reshape(-1,4)
    warm=np.array([np.flatnonzero((S==s).all(1))[0] for s in loc],dtype='<i2')
    allow=np.zeros(len(q),dtype='<u8')
    aux=np.zeros((len(q),len(S),(len(H)+63)//64),dtype='<u8')
    for s in range(0,len(q),64):
        v=q[s:s+64]
        n=len(v)
        ext=(v.reshape(-1,24).astype('f')@f.astype('f').T).astype('i2')
        ok=np.array([~angles(L[i:i+1],g,ext).any(1) for i in range(len(L))]).T.reshape(n,4,-1)
        good=ok[:,np.arange(4)[None,:],S].all(2)
        allow[s:s+n]=(good.astype('u8')<<np.arange(len(S),dtype='u8')).sum(1)
        ext=(v.reshape(-1,24).astype('f')@H[:,:24].astype('f').T).astype('i2')
        bad=np.array([angles(L[i:i+1],H[:,24:],ext) for i in range(len(L))]).transpose(1,0,2).reshape(n,4,len(L),len(H))
        wrong=bad[:,np.arange(4)[None,:],S].any(2)
        p=np.zeros((*wrong.shape[:-1],aux.shape[-1]*64),dtype=bool)
        p[...,:len(H)]=wrong
        aux[s:s+n]=np.packbits(p,axis=-1,bitorder='little').view('<u8')
    assert all(int(b)>>int(i)&1 for b,i in zip(allow,warm))
    assert not aux[np.arange(len(warm)),warm].any()
    print('nonempty',(allow!=0).sum(),'warm',len(warm),flush=True)
    o=np.sort(X['owners'].reshape(len(q),8),axis=1)[:,::2]
    assert np.array_equal(np.repeat(o,2,axis=1),np.sort(X['owners'].reshape(len(q),8),axis=1))
    with (a.folder/f'{a.palette}.bin').open('wb') as out:
        for x in (np.array([len(q),len(S),len(warm),len(H)],dtype='<i4'),
                  L.astype('i1'), S, o.astype('<i4'), allow, warm, aux):
            out.write(x.tobytes())


if __name__ == '__main__':
    main()
