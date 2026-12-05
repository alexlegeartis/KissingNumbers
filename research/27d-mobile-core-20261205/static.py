"""Run the quotient fitter on an exactly norm-restored mobile core."""
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'27d-boundary-propagation-20261205'))
import reverse
import multi_orbit


def init(a):
    with np.load(a.source) as z:
        I=z['I'];K=z['K'];F=z['floor'].astype('f8');
        if a.keep_bw:F=np.r_[F,z['bw']]
    F/=np.linalg.norm(F,axis=1,keepdims=True)
    H=np.ascontiguousarray(F[:,I]);J=np.ascontiguousarray(F[:,K]);reverse.PROJ_H=H;reverse.PROJ_J=J
    sg=np.sign(J[np.arange(len(J)),(J!=0).argmax(1)]);sg[sg==0]=1
    R,iv=np.unique(J*sg[:,None],axis=0,return_inverse=True)
    return R,iv.ravel()


reverse.init=init
if __name__=='__main__':multi_orbit.main()
