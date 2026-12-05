"""Find small coupled exchanges across the incumbent and incoming square states."""
import argparse
from pathlib import Path
import numpy as np
from numba import njit
from menus import lines, menu


def data(folder, variant):
    with np.load(folder/'cycles.npz') as z:
        stock={k:z[k] for k in z.files}
    m=menu(variant)
    l=lines()
    rel=(l@l.T)**2
    nl=(l*l).sum(1)
    gap=np.arange(33,dtype='i2')[:,None,None]
    cap=64-(gap**2*nl[None,:,None]*nl[None,None,:]<1024*rel).sum(0)
    f=np.ascontiguousarray(cap[m[:,None,:,None],m[None,:,None,:]].astype('i1'))
    a=np.memmap(folder/'interfaces.bin',offset=4,
                dtype=[('a','i4'),('b','i4'),('g','i1',(16,))],mode='r')
    buf=(folder/f'{variant}.bin').read_bytes()
    n,k,o,h=np.frombuffer(buf,count=4,dtype='<i4')
    pt=16+9*3+4*k+16*n
    allow=np.frombuffer(buf[pt:pt+8*n],dtype='<u8')
    warm=np.frombuffer(buf[pt+8*n:pt+8*n+2*o],dtype='<i2').astype('i4')
    aux=np.frombuffer(buf[pt+8*n+2*o:],dtype='<u8').reshape(n,k,5)
    owner=np.sort(stock['owners'].reshape(n,8),axis=1)[:,::2].copy()
    return stock,a,allow,warm,aux,owner,f


@njit
def shares(a,b):
    for x in a:
        for y in b:
            if x==y:
                return True
    return False


@njit
def conflict(g, cap):
    for i in range(4):
        for j in range(4):
            if g[4*i+j]>cap[i,j]:
                return True
    return False


@njit
def price(a,b,g, warm, allowed, owners, caps):
    n=len(allowed)
    o=len(warm)
    k=len(caps)
    count=np.zeros((n,k),dtype=np.int16)
    out=np.full((n,k,20),-1,dtype=np.int16)
    for e in range(len(a)):
        i,j=int(a[e]),int(b[e])
        if i>=o:
            break
        if allowed[j]==0:
            continue
        overlap=shares(owners[i],owners[j])
        for c in range(k):
            if (allowed[j]>>c)&1 and (overlap or conflict(g[e],caps[warm[i],c])):
                t=count[j,c]
                if t<out.shape[2]:
                    out[j,c,t]=i
                count[j,c]+=1
            if j<o and (allowed[i]>>c)&1 and (overlap or conflict(g[e],caps[c,warm[j]])):
                t=count[i,c]
                if t<out.shape[2]:
                    out[i,c,t]=j
                count[i,c]+=1
    return count,out


@njit
def gate_pairs(body, owner, node, state, caps):
    a=[];b=[]
    for i in range(len(node)):
        x=node[i]
        for j in range(i):
            y=node[j]
            if x==y or shares(owner[x],owner[y]):
                a.append(i);b.append(j)
                continue
            g=caps[state[i],state[j]]
            bad=False
            for u in range(4):
                for v in range(4):
                    d=0
                    for k in range(24):
                        d+=int(body[x,u,k])*int(body[y,v,k])
                    if d>g[u,v]:
                        bad=True
                        break
                if bad:
                    break
            if bad:
                a.append(i);b.append(j)
    return a,b


def prepare(folder, variant):
    stock, entries, allow, warm, aux, owner, cap=data(folder,variant)
    cnt, blockers=price(entries['a'],entries['b'],entries['g'],warm,allow,owner,cap)
    # Owner collisions below the geometry interface threshold are included too.
    by_root={}
    for i,o in enumerate(owner[:len(warm)]):
        for r in o:
            assert r not in by_root
            by_root[r]=i
    o=len(warm)
    for j in range(o,len(allow)):
        for i in sorted({by_root[r] for r in owner[j] if r in by_root}):
            if np.max(stock['body'][i]@stock['body'][j].T)>32:
                continue
            for k in np.flatnonzero((allow[j]>>np.arange(len(cap),dtype='u8'))&1):
                if cnt[j,k]<blockers.shape[-1]:
                    blockers[j,k,cnt[j,k]]=i
                cnt[j,k]+=1
    valid=((allow[:,None]>>np.arange(len(cap),dtype='u8'))&1)!=0
    use=valid&(cnt<=18)
    use[:o][np.arange(o),warm]=False
    a,b=np.where(use)
    ix=blockers[a,b]
    assert np.all((ix>=0).sum(1)==cnt[a,b])
    print('candidate states',len(a),'counts',np.unique(cnt[a[a>=o],b[a>=o]],return_counts=True),flush=True)
    mask=np.unpackbits(aux[a,b].view('u1'),axis=1,bitorder='little')[:,:stock['aux'].shape[0]]
    np.savez_compressed(folder/f'{variant}-windows.npz',node=a,state=b,block=ix,aux=mask,
                         body=stock['body'],owner=owner,old=warm,caps=cap)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('palette', choices=('native','mixed','split'))
    a=p.parse_args()
    prepare(a.folder,a.palette)
