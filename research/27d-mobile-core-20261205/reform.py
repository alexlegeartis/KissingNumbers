"""Certify the best splice with a whole surrounding layer, not a local count."""
import argparse
import json
from pathlib import Path
import subprocess
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from settle import blocks, floor, key
from hinge import make_d3


def exclude_set(X,F):
    z=np.sort(key(F));x=key(X);j=np.searchsorted(z,x);j=np.minimum(j,len(z)-1);return X[x!=z[j]]


def match(U,V,shape):
    g=csr_matrix((np.ones(len(U),dtype='i1'),(U,V)),shape=shape);m=maximum_bipartite_matching(g,perm_type='column');im=np.full(shape[1],-1,'i4');j=np.flatnonzero(m>=0);im[m[j]]=j
    l=m<0;r=np.zeros(shape[1],bool);front=np.flatnonzero(l).tolist();edge=g.indices;ptr=g.indptr
    for u in front:
        for v in edge[ptr[u]:ptr[u+1]]:
            if r[v] or m[u]==v:continue
            r[v]=True;w=im[v]
            if w>=0 and not l[w]:l[w]=True;front.append(w)
    assert not (l[U]&~r[V]).any();assert int((~l).sum())+int(r.sum())==len(j);return l,~r,len(j)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('scaffold',type=Path);p.add_argument('module',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--mode',choices=('equator','incumbent','both'),default='equator');p.add_argument('--alternate',type=Path);p.add_argument('--verify',type=Path)
    a=p.parse_args();db=dict(np.load(a.scaffold));z=np.load(a.module);S=np.load(a.stock);I=db['I'];raw=db['floor'];F=floor(db,z)
    drop=z.get('deleted',np.empty(0,'i4'));f=np.ones(len(F),bool);f[drop]=False;F=F[f]
    R=z['rays'].astype('i4') if 'rays' in z.files else np.rint(z['xyz']*100000000).astype('i4')
    M=np.empty((0,27),'i4')
    if int(z['angles'][1]):
        u=z['axes'].reshape(-1,2);full,change,_=make_d3(db,z['angles'],u[:,0],u[:,1]);M=full[change]
    def run(label,X):
        orig=len(X);he=((X[:,24:]==0).all(1)&((X[:,I].astype('i4')**2).sum(1)==32));X=exclude_set(X[~he].astype('i4'),F)
        n0=len(X)
        if len(M) and label!='equator':
            v,u=blocks(M,X);keep=np.ones(len(X),bool);keep[np.unique(u)]=False;X=X[keep]
        v,u=blocks(R,X);r,y,n=match(v,u,(len(R),len(X)));rows=np.r_[F,X[y],R[r]]
        ans=dict(mode=label,before=orig,rim=n0,core=len(F),warp_cost=n0-len(X),old_kept=int(y.sum()),donors_kept=int(r.sum()),
                 edges=len(v),matching=n,overall=len(rows),with_all_donors=len(F)+len(X)-len(np.unique(u))+len(R))
        if a.verify:
            f=a.output.with_name(f'{a.output.stem}_{label}.bin')
            with f.open('wb') as b:np.array([len(rows),0],dtype='<i4').tofile(b);rows.astype('<i4').tofile(b)
            ans['proof']=json.loads(subprocess.run([a.verify,f],check=True,text=True,capture_output=True).stdout);f.unlink()
        print(json.dumps(ans),flush=True);return ans
    if a.mode in ('equator','both'):
        X=np.r_[np.pad(S['shell'],((0,0),(0,3))),db['poles']];result=run('equator',X)
    if a.mode in ('incumbent','both'):
        X=np.load(a.alternate)['coordinates'] if a.alternate else S['base'];result=run('incumbent',X)


if __name__=='__main__':main()
