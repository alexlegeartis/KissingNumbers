"""Generate scratch inputs from the dated, pinned certificates."""
import argparse
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
RESEARCH=HERE.parent
sys.path.insert(0,str(RESEARCH/'26-27-coupled-rebuild-20261204'))
from native import load


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--donors',action='store_true',help='include optional local atlas and head-retiling archives')
    a=p.parse_args()
    head=RESEARCH/'26-27-head-retiling-20261204/data'
    atlas=RESEARCH/'26-27-network-fold-20261204/data'
    if a.donors:
        needed=[p for d in (26,27) for p in
                (head/f'retiling{d}.npz',head/f'bank{d}.npz',atlas/f'exchanges{d}.npz')]
        missing=[str(p.relative_to(RESEARCH)) for p in needed if not p.is_file()]
        if missing:
            p.error('optional local donor archives are missing: '+', '.join(missing))
    a.folder.mkdir(exist_ok=True,parents=True)
    file=RESEARCH.parent/'verifications/improved/dim26-ambient-guard-rebuild/data/takhanov26.npz'
    for d in (26,27):
        shell,x,f,den=load(d,file)
        retiled=x.copy()
        bank=np.zeros((0,d),dtype='i2')
        if a.donors:
            R=np.load(head/f'retiling{d}.npz')
            retiled[R['delete']]=R['added']
            A=np.load(atlas/f'exchanges{d}.npz')
            bank=np.r_[np.load(head/f'bank{d}.npz')['points'],
                       A['nums'][(A['dens']==1)&(A['radicals']==0).all(1)]].astype('i2')
        np.savez_compressed(a.folder/f'init{d}.npz', shell=shell,integer=x.astype('i2'),
                            retiled=retiled.astype('i2'),frac=f,den=den,bank=bank)


if __name__=='__main__':
    main()
