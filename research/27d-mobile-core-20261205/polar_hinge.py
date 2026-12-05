"""Find independent, nonuniform heavy-fibre motions that preserve a grown layer."""
import argparse
from itertools import product
import json
from pathlib import Path
import subprocess
import numpy as np
from hinge import parts


def inputs(path):
    z=np.load(path);Y=z['xyz'] if 'xyz' in z.files else z['rays'].astype('f8');return Y/np.linalg.norm(Y,axis=1,keepdims=True)


def residues(Y,F,H,group,I,J):
    A=np.ascontiguousarray(F[group.ravel()][:,J].astype('f').T);N=len(Y);out=np.empty((N,len(H)),'f');L=Y[:,J].astype('f')
    for i in range(0,N,256):out[i:i+256]=(L[i:i+256]@A).reshape(-1,len(H),512).max(2)/np.sqrt(128)
    return out, Y[:,I]@(H.astype('f8').T/np.sqrt(128.))


def palette(a):
    U=np.array(list(product(np.arange(-a.radius,a.radius+1),repeat=3)),'i4');N=(U*U).sum(1);m=np.arange(a.m0,a.m1+1,dtype='i4')[:,None]
    q=m*m+2*N;p=m*m-2*N;t=16*m[:,:,None]*U
    use=(p>.22*q)&(p<np.cos(a.min_angle)*q)&(p>0)&(N>0)
    Y=np.c_[p[use],q[use],t[use]];Y//=np.gcd.reduce(abs(Y),axis=1)[:,None];Y=np.unique(Y,axis=0);p,q=Y[:,:2].T;t=Y[:,2:];s=32*q*q
    assert (32*p*p+(t*t).sum(1)==s).all()
    return Y


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('target',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--secondary',type=Path);p.add_argument('--radius',type=int,default=5);p.add_argument('--m0',type=int,default=4);p.add_argument('--m1',type=int,default=31)
    p.add_argument('--min-angle',type=float,default=.10);p.add_argument('--trials',type=int,default=700);p.add_argument('--seed',type=int,default=7291);p.add_argument('--verify',type=Path)
    a=p.parse_args();D=dict(np.load(a.stock));F,I,J,H,g=parts(D);Q=H@H.T;anti=np.argmin(Q,axis=1);use=np.flatnonzero(np.arange(len(H))<anti)
    A=palette(a);X=inputs(a.target);E0,V0=residues(X,F,H,g,I,J);E=E0[:,use];V=V0[:,use];assert np.max(abs(E-E0[:,anti[use]]))<3e-7
    P=A[:,0]/A[:,1];T=A[:,2:]/(np.sqrt(128)*A[:,1,None]);A_dir=A[:,2:]//np.gcd.reduce(abs(A[:,2:]),axis=1)[:,None]
    cap=np.linalg.norm(X[:,24:],axis=1)*np.linalg.norm(T,axis=1).max();old=E+abs(V);m=.5-6e-7
    if a.secondary:
        Y=inputs(a.secondary);Ey,Vy=residues(Y,F,H,g,I,J);V1=Vy[:,use];E1=Ey[:,use];loss=np.maximum(0,(E1+abs(V1))-.5)
    rows=[];pis=[];cost=[];Dmax=[]
    for ix,u in enumerate(use):
        ids=np.flatnonzero(old[:,ix]+cap>m);f=E[ids,ix];v=V[ids,ix];Z=np.ascontiguousarray(X[ids,24:].T)
        H0=[]
        for k in range(0,len(A),384):
            at=slice(k,k+384);d=abs(T[at]@Z+P[at,None]*v)+f
            j=np.flatnonzero(d.max(1,initial=0)<=m);H0.extend((k+j).tolist())
        b=np.array(H0,'i4');Dmax.append([int(u),len(b),float(P[b].min(initial=1.))]);
        if not len(b):continue
        dir=A_dir[b];_,i0=np.unique(dir,axis=0,return_index=True);i1=np.unique(dir[::-1],axis=0,return_index=True)[1];b=b[np.union1d(i0,len(b)-1-i1)]
        pol=np.ones(len(b))*0
        if a.secondary:
            y=np.flatnonzero(E1[:,ix]+abs(V1[:,ix])+np.linalg.norm(Y[:,24:],axis=1)*.5>.498)
            LO=loss[y,ix]**2
            for k in range(0,len(b),96):
                j=b[k:k+96];delta=np.maximum(0,E1[y,ix]+abs(P[j,None]*V1[y,ix]+T[j]@Y[y,24:].T)-.5)**2
                pol[k:k+len(j)]=(delta-LO).sum(1)
        rows.extend([u]*len(b));pis.extend(b.tolist());cost.extend(pol.tolist())
    rows=np.asarray(rows,'i4');pis=np.asarray(pis,'i4');cost=np.asarray(cost);print(json.dumps(dict(palette=len(A),options=len(rows),available=len(np.unique(rows)),max_angle=float(np.arccos(P[pis].min(initial=1.))),target=len(X),heads=Dmax)),flush=True)
    if not len(rows):return
    Z=A[pis].astype('i8');p,q=Z[:,:2].T;t=Z[:,2:];rng=np.random.default_rng(a.seed);best=[];obj=(-1.,-1.)
    strength=(1-P[pis]**2);objbase=np.argsort(cost)
    for k in range(a.trials):
        score=(.17+strength)*rng.lognormal(0,.82,len(t))
        if a.secondary and k%3==0:score-=cost*(2**(k%15-2))
        rem=np.ones(len(t),bool);chosen=[]
        for j in np.argsort(-score):
            if not rem[j]:continue
            chosen.append(j);u=rows[j];d=Q[u,rows].astype('i8')
            h=d*p[j]*p+t@t[j];lim=abs(d)*q[j]*q;rem&=(abs(h)<=lim)&(rows!=u)
        v0=(len(chosen),float(strength[chosen].sum()))
        if v0>obj:obj=v0;best=chosen
    assert best
    W=F.copy();move=[];params=[]
    for j in best:
        o=rows[j];m=g[[o,anti[o]]].ravel();W[m]*=q[j];W[np.ix_(m,I)]=F[m][:,I]*p[j]
        W[g[o],24:]=t[j];W[g[anti[o]],24:]=-t[j];move.extend(m.tolist());params.append([int(o),*Z[j].tolist()])
    m=np.array(sorted(move),'i4');d=dict(moved=len(m),pairs=len(best),energy=obj[1],target=len(X),parameters=params)
    if a.verify:
        z=np.load(a.target);xx=np.rint(X*100000000).astype('i4') if 'xyz' in z.files else z['rays'].astype('i4');keep=np.ones(len(W),bool);keep[m]=False
        f=a.output.with_suffix('.bin');ZZ=np.r_[W[keep],W[~keep],xx]
        with f.open('wb') as b:np.array([len(ZZ),sum(keep)],dtype='<i4').tofile(b);ZZ.astype('<i4').tofile(b)
        p=subprocess.run([a.verify,f],check=True,text=True,capture_output=True);print(p.stdout.strip(),flush=True);d['proof']=json.loads(p.stdout);f.unlink()
    print(json.dumps(d),flush=True);D.update(floor=W,warp_rows=m,warp=json.dumps(d),parameters=params);np.savez_compressed(a.output,**D)


if __name__=='__main__':main()
