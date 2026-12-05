"""Seed a joint 301-point head rebuild with a 13-point lifted pole code."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

def unit(x):
    return x/np.linalg.norm(x,axis=1,keepdims=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--seed',type=int,default=9191);p.add_argument('--count',type=int,default=12)
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    z=np.load(a.phases);X=z['base']
    idx=z['guards'];F=X[idx]/np.sqrt(128)
    old=F[np.any(F[:,:24],axis=1)]
    D=F[~np.any(F[:,:24],axis=1),24:]
    assert len(D)==12 and len(old)==288
    ii,jj=np.triu_indices(13,1)
    rng=np.random.default_rng(a.seed)
    def energy(x,threshold):
        v=x.reshape(-1,3)
        n=np.linalg.norm(v,axis=1,keepdims=True);y=v/n
        g=np.maximum((y@y.T)[ii,jj]-threshold,0.)
        H=np.zeros((13,13));H[ii,jj]=g;H+=H.T
        grad=2*H@y
        return float(g@g),((grad-(grad*y).sum(1,keepdims=True)*y)/n).ravel()
    menu=[]
    for i in range(75):
        v0=np.r_[D,unit(rng.normal(size=(1,3)))]
        if i%4==0:
            v0=unit(rng.normal(size=(13,3)))
        else:
            v0+=rng.normal(0,.12 if i%2 else .3,v0.shape)
        res=minimize(energy,v0.ravel(),args=(.517,),jac=True,
                     method='L-BFGS-B',options=dict(maxiter=760,gtol=1e-10,ftol=1e-18,maxcor=14))
        V=unit(res.x.reshape(13,3))
        peak=float((V@V.T)[ii,jj].max())
        menu.append((peak,V))
    menu.sort(key=lambda t:t[0])
    H=np.eye(13)-np.ones((13,13))/13
    H=unit(H)
    Y=z['base'][z['mid']].astype('f')/np.sqrt(128)
    W=Y[:,24:]
    pars=[]
    for rep in range(a.count):
        peak,v=menu[rep%min(len(menu),10)]
        if rep%4==1:
            v=v@Rotation.random(random_state=rng).as_matrix()
        elif rep%4==3:
            mat=Rotation.from_rotvec(rng.normal(0,.33,3)).as_matrix()
            v=v@mat
        u=rng.normal(size=(24,13))
        body=H@np.linalg.qr(u)[0].T
        body=unit(body)
        s=max(.075,1-(.5+1./12)/(peak+1./12)+.01)+.02*(rep%4)
        planes=np.c_[body*np.sqrt(s),v*np.sqrt(1-s)]
        assert (planes@planes.T)[ii,jj].max()<=.5+1e-8
        Xn=np.r_[planes,old]
        if rep%5==1:
            Xn[13:]=unit(Xn[13:]+rng.normal(0,.022,(288,27)))
        initial=float((planes@Y.T).max())
        np.savez_compressed(a.output/f'pole{rep:02d}.npz',new=Xn,drop=idx)
        print(json.dumps(dict(seed=rep,three_dimensional_peak=peak,squared_body=s,
                              initial_midpoint_dot=initial)),flush=True)
if __name__=='__main__':main()
