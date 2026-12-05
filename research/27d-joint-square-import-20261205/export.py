"""Export a cycle assignment and replay it against the complete Leech shell."""
import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np
from menus import lines, menu
from windows import data

HERE=Path(__file__).resolve().parent


def verifier():
    loc=HERE.parent/'26-27-network-fold-20261204'/'verify.py'
    spec=importlib.util.spec_from_file_location('verify_fold',loc)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.verify


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('palette', choices=('native','mixed','split'))
    parser.add_argument('solution',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    stock,_,allowed,_,aux,_,_=data(args.folder,args.palette)
    report=json.loads(args.solution.read_text())
    sel=np.array(sorted((int(k),v) for k,v in report['coordinates'].items()))
    i,k=sel.T
    assert np.all((allowed[i]>>k.astype('u8'))&1)
    stay=np.bitwise_or.reduce(aux[i,k]).view('u1')
    stay=~np.unpackbits(stay,bitorder='little')[:len(stock['aux'])].astype(bool)
    if report['count']==196560+256+4*len(i):
        stay[:]=False
    A=stock['body'][i].reshape(-1,24)
    E=stock['owners'][i].reshape(-1,2)
    T=lines()[menu(args.palette)[k]].reshape(-1,3)
    radical=np.sum(T*T,axis=1)==1
    zero_body=np.zeros_like(A)
    a=np.c_[A,np.where(radical[:,None],0,4*T)]
    b=np.c_[zero_body,np.where(radical[:,None],4*T,0)]
    a=np.r_[a,np.c_[A,-a[:,24:]]]
    b=np.r_[b,-b]
    a=np.r_[a,np.c_[stock['fixed_body'],stock['fixed_tail']],
             np.c_[stock['fixed_body'],-stock['fixed_tail']],stock['aux'][stay]]
    b=np.r_[b,np.zeros((2*len(stock['fixed_body'])+stay.sum(),27),dtype='i2')]
    owner=np.r_[E,E,stock['fixed_owner'],stock['fixed_owner']]
    omit=np.unique(owner)
    actual=196560-len(omit)+len(a)
    assert actual==report['count']
    np.savez_compressed(args.output,a=a.astype('i2'),b=b.astype('i2'),
                         owners=owner,omit=omit,count=actual,radicand=2)
    verifier()(args.output)


if __name__=='__main__':
    main()
