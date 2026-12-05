"""Check reduced reverse modules, and assign literal blockers to fresh donor banks."""
import argparse
from collections import Counter
import json
from math import isqrt
from pathlib import Path
import subprocess
import sys
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'27d-contracted-seams-20261205'))
from price import blocks,exact


def floor(db,bw,thin=False):
    z=db['floor']
    if thin:z=z[(z[:,db['I']].astype('i4')**2).sum(1)!=128]
    return np.r_[z,db['bw']] if bw else z


def rays(z):
    if 'xyz' in z.files:return np.rint(z['xyz']*100000000).astype('i4')
    return z['rays'].astype('i4')


def witness(a):
    D=np.load(a.stock);X=np.load(a.incumbent)['base'] if a.incumbent else None
    a.output.mkdir(exist_ok=True,parents=True)
    files=[]
    for spec in a.fits:
        if spec.is_file():files.append(spec)
        else:
            cand=sorted([(float(np.load(f)['maxdot']),f) for f in spec.glob('*.npz')]);
            if cand:files.append(cand[0][1])
    for f in files:
        z=np.load(f);R=rays(z);F=floor(D,bool(z['keep_bw']),bool(z.get('thin',False)));assert (np.einsum('ij,ij->i',F.astype('i4'),F)==128).all()
        base=a.output/f'{f.parent.name}_{f.stem}';raw=base.with_suffix('.bin')
        name=base.with_suffix('.npz');nr=len(R);nf=len(F)
        if float(z.get('maxdot',-1))>=.5:continue
        if 'scaffold' in z.files:assert nf==int(z['scaffold'])
        phase=z.get('orbit',z.get('phase',np.empty((0,27),'i2')))
        if len(phase):
            assert (abs(phase)==1).all() and (phase[0]==1).all() and nr%len(phase)==0
            width=nr//len(phase)
            assert np.array_equal(R.reshape(len(phase),width,27),R[:width][None,:,:]*phase[:,None,:])
        with raw.open('wb') as h:
            np.array([nr+nf,0 if a.full else nf],dtype='<i4').tofile(h);np.r_[F,R].astype('<i4').tofile(h)
        p=subprocess.run([a.verifier,str(raw)],check=True,text=True,capture_output=True)
        v=json.loads(p.stdout);raw.unlink()
        np.savez_compressed(name,rays=R,keep_bw=z['keep_bw'],thin=z.get('thin',False),sites=z.get('rows',z.get('anchors',z.get('sites',np.array([],dtype='i4')))),phase=z.get('orbit',z.get('phase',np.array([],dtype='i2'))),
                            anchor=z.get('anchor',-1),scaffold=nf,singleton=z.get('singleton',False),sizes=z.get('sizes',np.array([],dtype='i4')))
        ans=dict(file=str(name),module=nr,**v)
        if X is not None:
            u,v=blocks(R,X);s=np.unique(v);I=D['I'];P=D['centre'];anc=z.get('rows',P[:0]);dels=len(s)
            if len(anc):
                flag=np.zeros(len(X),bool)
                for i in anc:flag|=((X[:,I]==P[i]).all(1)&(X[:,24:]==0).all(1))
                ans.update(orig_equatorial=int(flag.sum()),orig_equatorial_hit=int(flag[s].sum()))
            ans.update(deletions=dels,net=int(nr-dels),min_price=int(np.bincount(u,minlength=nr).min()))
        print(json.dumps(ans),flush=True)


def match(R,X,U,V):
    g=csr_matrix((np.ones(len(U),dtype='i1'),(U,V)),shape=(len(R),len(X)))
    m=maximum_bipartite_matching(g,perm_type='column');chosen=np.flatnonzero(m>=0)
    assert len(np.unique(m[chosen]))==len(chosen)
    assert all(exact(R[i],X[m[i]]) for i in chosen)
    return g,m


def chords(a):
    z=np.load(a.bank);Y=z['donor'][z['price']<=a.ceiling];W=Y.copy();W[:,24:]*=-1;R=np.unique(np.r_[Y,W],axis=0).astype('i2')
    X=np.load(a.stock)['base'];f=np.flatnonzero((np.count_nonzero(X[:,24:],axis=1)==2)&(abs(X[:,24:]).max(1)==4));assert len(f)==26496
    T=np.ascontiguousarray(X[f].astype('f').T);q=R.astype('i8');C=np.array([isqrt(32*int(n)) for n in np.einsum('ij,ij->i',q,q)]);uu=[];vv=[]
    for i in range(0,len(R),128):
        U,V=np.where(R[i:i+128].astype('f')@T>C[i:i+128,None]);uu.append(U+i);vv.append(f[V])
    u=np.concatenate(uu);v=np.concatenate(vv);g,m=match(R,X,u,v);d=np.bincount(u,minlength=len(R))
    print(json.dumps(dict(rays=len(R),edges=len(u),matched=int((m>=0).sum()),columns=int(len(np.unique(v))),min_price=int(min(d)),
                          per_ray_prices=dict(Counter(d.tolist())))),flush=True)
    np.savez_compressed(a.output,donor=R,index=g.indices,ptr=g.indptr,match=m,ceiling=a.ceiling)


def harvest(a):
    X=np.load(a.stock)[a.key];R=np.unique(np.concatenate([rays(np.load(f)) for f in a.fits]),axis=0)
    u,v=blocks(R,X);ds=np.bincount(u,minlength=len(R));sel=(ds<=a.ceiling)
    i=np.cumsum(sel)-1;q=sel[u];g,m=match(R[sel],X,i[u[q]],v[q]);j=np.flatnonzero(m<0)
    print(json.dumps(dict(rows=len(R),kept=int(sel.sum()),edges=g.nnz,matched=len(m)-len(j),unmatched=len(j),standalone=int((ds==0).sum()),
                          at_most_one=int((ds<=1).sum()),at_most_four=int((ds<=4).sum()))),flush=True)
    np.savez_compressed(a.output,rays=R[sel],index=g.indices,ptr=g.indptr,match=m)


def main():
    p=argparse.ArgumentParser(description=__doc__);a=p.add_subparsers(dest='mode',required=True)
    q=a.add_parser('witness');q.add_argument('stock',type=Path);q.add_argument('verifier',type=Path);q.add_argument('output',type=Path);q.add_argument('fits',type=Path,nargs='+')
    q.add_argument('--incumbent',type=Path);q.add_argument('--full',action='store_true')
    q=a.add_parser('chords');q.add_argument('stock',type=Path);q.add_argument('bank',type=Path);q.add_argument('output',type=Path);q.add_argument('--ceiling',type=int,default=29)
    q=a.add_parser('harvest');q.add_argument('stock',type=Path);q.add_argument('output',type=Path);q.add_argument('fits',type=Path,nargs='+')
    q.add_argument('--key',default='base');q.add_argument('--ceiling',type=int,default=12)
    o=p.parse_args();{'witness':witness,'chords':chords,'harvest':harvest}[o.mode](o)


if __name__=='__main__':main()
