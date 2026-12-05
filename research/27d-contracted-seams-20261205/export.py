"""Export exact direction rays and the independently checked comparison stream."""
import argparse
from pathlib import Path
import numpy as np


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock',type=Path);p.add_argument('iterate',type=Path)
    p.add_argument('certificate',type=Path);p.add_argument('stream',type=Path)
    p.add_argument('--full',action='store_true');a=p.parse_args()
    q=np.load(a.stock);w=np.load(a.iterate)
    d=np.rint(w['xyz']*100000000).astype('i4') if 'xyz' in w.files else w['rays'].astype('i4')
    assert np.all((d.astype('i8')**2).sum(1)>0)
    scope=str(w['scope']);I=w['keep']
    if scope=='relaxed':old=q['clean_floor'].astype('i4')
    elif scope=='clean':old=np.r_[q['clean_floor'],q['clean_native'][I]].astype('i4')
    else:
        assert scope=='pinned'
        old=q['base'][I].astype('i4')
    np.savez_compressed(a.certificate,rays=d,scope=scope,sites=w['sites'],keep=I)
    with a.stream.open('wb') as f:
        np.array([len(old)+len(d),0 if a.full else len(old)],dtype='<i4').tofile(f)
        old.astype('<i4').tofile(f);d.astype('<i4').tofile(f)


if __name__=='__main__':main()
