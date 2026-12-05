"""Exact collective motions of the 512-root heavy fibres."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import subprocess
import numpy as np


def k(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


def parts(D):
    F=D['floor'].astype('i4');I=D['I'];J=D['K'][:16]
    h2=(F[:,I]**2).sum(1);m=np.flatnonzero(h2==32);H,iv=np.unique(F[m][:,I],axis=0,return_inverse=True);iv=iv.ravel()
    m=m[np.argsort(iv)];assert len(H)==240 and len(m)==122880
    return F,I,J,H,m.reshape(240,512)


def triads(H):
    inv={tuple(x):i for i,x in enumerate(H.tolist())};anti=np.array([inv[tuple(-x)] for x in H]);out=set()
    r,s=np.where(H@H.T==-16)
    for i,j in zip(r,s):
        n=inv[tuple(-H[i]-H[j])];a=tuple(sorted([i,j,n]));b=tuple(sorted(anti[list(a)]));out.add(min(a,b))
    return sorted(out),anti


def make_d3(D,angles,octad,tail):
    F,I,J,H,group=parts(D);m,n=angles;p=m*m-n*n;q=m*m+n*n;s=2*m*n
    assert p>0 and 0<s<q
    mask=np.flatnonzero(((H==0)|(abs(H)==4)).all(1)&(H[:,np.setdiff1d(np.arange(8),octad)]==0).all(1))
    assert len(mask)==4*len(list(combinations(octad,2)))
    rows=group[mask].ravel();old=F[rows].copy();F[rows]*=q;F[np.ix_(rows,I)] = old[:,I]*p
    F[np.ix_(rows,np.asarray(tail)+24)]=old[:,I[octad]]*s
    assert ((F[rows].astype('i8')**2).sum(1)==128*q*q).all()
    return F,rows,dict(centres=mask.tolist(),octad=list(map(int,octad)),tail=list(map(int,tail)),q=q,cos=p/q)


def target_pressure(a,F,I,J,H,group):
    z=np.load(a.target);Y=z['xyz'] if 'xyz' in z.files else z['rays'].astype('f8');Y=Y/np.linalg.norm(Y,axis=1,keepdims=True)
    L=Y[:,J].astype('f');R=np.ascontiguousarray(F[group.ravel()][:,J].astype('f').T);N=len(Y)
    g=np.empty((N,240),'f');
    for c in range(0,N,256):g[c:c+256]=(L[c:c+256]@R).reshape(-1,240,512).max(2)/np.sqrt(128)
    p=Y[:,I]@(H.astype('f8').T/np.sqrt(128));return Y,g,p


def make_a2(D,angles,a):
    F,I,J,H,group=parts(D);U,anti=triads(H);C=np.array(U);m,n=angles;p=m*m-2*n*n;q=m*m+2*n*n;s=16*m*n
    assert p>0 and 3*s*s<=64*q*q
    lines=np.minimum(np.arange(len(H)),anti);triad_options=[];asset=[]
    if a.target:
        Y,E,V=target_pressure(a,F,I,J,H,group);assert np.allclose(E,E[:,anti]);P=E+abs(V)
        point=np.maximum(0,P-.49997);asset=[len(Y),float(P.max()),int((P>.5).sum())]
        for ax in range(3):
            options=[]
            for sig in (-1,1):
                W=E+abs(V*(p/q)+sig*Y[:,24+ax,None]*(s/(q*np.sqrt(128))))
                dn=(np.maximum(0,W-.49997)**1.85-point**1.85).sum(0);w=dn[C].sum(1)
                for i in np.argsort(w)[:160]:options.append((float(w[i]),int(i),sig))
            triad_options.append(sorted(options))
    else:
        rng=np.random.default_rng(a.seed)
        triad_options=[[(0.,int(i),1) for i in rng.permutation(len(U))] for _ in range(3)]
    best=(np.inf,[])
    # Different triangles are allowed to have any E8 angle, as their introduced
    # tail directions will be orthogonal. Their root-line sets must be disjoint.
    for c,i,si in triad_options[0][:80]:
        u=set(lines[C[i]].tolist())
        for d,j,sj in triad_options[1][:80]:
            v=set(lines[C[j]].tolist())
            if u&v:continue
            v|=u
            for e,h,sh in triad_options[2][:100]:
                if v&set(lines[C[h]].tolist()):continue
                if c+d+e<best[0]:best=(c+d+e,[(i,si),(j,sj),(h,sh)])
                break
    assert best[1]
    rows=[];picked=[]
    orig=F.copy()
    for ax,(u,sg) in enumerate(best[1]):
        g=C[u] if sg==1 else anti[C[u]];r=group[g].ravel();t=group[anti[g]].ravel();b=np.r_[r,t]
        F[b]*=q;F[np.ix_(b,I)] = orig[b][:,I]*p
        F[r,24+ax]=s;F[t,24+ax]=-s;rows.extend(b.tolist());picked.append(g.tolist())
    rows=np.array(sorted(rows),'i4');assert len(rows)==len(np.unique(rows))==9216
    exact=(F[rows].astype('i8')**2).sum(1);assert (exact==128*q*q).all()
    ends=dict(centres=picked,raw6144=asset,q=q,cos=p/q,target_delta=best[0],all_a2=len(U))
    if a.target:
        Z=F.copy();hh=Z[group[:,0]].astype('f8');hh=hh/np.linalg.norm(hh,axis=1,keepdims=True)
        E2=E+abs(Y[:,I]@hh[:,I].T+Y[:,24:]@hh[:,24:].T)
        ends.update(target_after=[len(Y),float(E2.max()),int((E2>.5).sum())])
    return F,rows,ends


def invariant(F,G):
    # Norms can vary but scaled rows within any one orbit have equal norm.
    u=np.sort(k(F));rank=len(G).bit_length()-1
    for v in G[1<<np.arange(rank)]:assert np.array_equal(u,np.sort(k(F*v)))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--mode',choices=('d3','a2'),default='d3');p.add_argument('--phase',type=Path);p.add_argument('--target',type=Path)
    p.add_argument('--angles',type=int,nargs=2,default=(5,2));p.add_argument('--axes',type=int,nargs='+');p.add_argument('--seed',type=int,default=8803)
    p.add_argument('--verify',type=Path);a=p.parse_args();D=dict(np.load(a.stock));F,I,J,H,group=parts(D)
    G=[]
    if a.phase:
        z=np.load(a.phase);G=z.get('orbit',z.get('phase'));i,j=np.where((G[:,I].T[:,None,:]==G[:,24:].T[None,:,:]).all(2))
    if a.mode=='d3':
        if a.axes:
            y=np.array(a.axes,dtype=int).reshape(-1,2);i,j=y[:,0],y[:,1]
        elif len(G):
            opts=list(zip(i.tolist(),j.tolist()));r=max((b for m in range(1,4) for b in combinations(opts,m) if len({x for x,y in b})==len({y for x,y in b})==len(b)),key=len,default=[])
            if not len(r):raise ValueError('No matching phase characters')
            i,j=np.array(r).T
        else:i,j=np.arange(3),np.arange(3)
        F,m,meta=make_d3(D,a.angles,i,j)
        if len(G):invariant(F,G)
    else:F,m,meta=make_a2(D,a.angles,a)
    if a.verify:
        old=np.ones(len(F),bool);old[m]=False;Z=np.r_[F[old],F[~old]];f=a.output.with_suffix('.bin')
        with f.open('wb') as w:np.array([len(Z),int(old.sum())],dtype='<i4').tofile(w);Z.astype('<i4').tofile(w)
        proof=subprocess.run([a.verify,f],check=True,text=True,capture_output=True);print(proof.stdout.strip(),flush=True);f.unlink()
    ans=dict(floor=len(F),moved=len(m),**meta);print(json.dumps(ans),flush=True)
    D.update(floor=F,warp_rows=m,phase=G,warp=json.dumps(ans));np.savez_compressed(a.output,**D)


if __name__=='__main__':main()
