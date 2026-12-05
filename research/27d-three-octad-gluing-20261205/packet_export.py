"""Reconstruct and exactly check a whole light-frame packet."""
import argparse
import importlib.util
from pathlib import Path
import numpy as np
from packet import light_frames, make_options, packet


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('selection',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--chart',type=int,default=0)
    parser.add_argument('--label',type=int,default=0)
    parser.add_argument('--plane',type=int)
    args=parser.parse_args()
    X=np.load(args.stock)
    maps=light_frames(X)
    I,W,F,_=packet(X,args.chart,args.label,maps)
    choices=make_options(args.plane)
    chosen=np.fromstring(args.selection.read_text(),sep=' ',dtype='i4')
    assert len(chosen)==256
    coords,parents=[],[]
    for w,f,j in zip(W,F,chosen):
        if j<0:
            continue
        for a,b,u,v,p,q,s,t in choices[j]:
            y,z=w.copy(),w.copy()
            y[I]+=u*f[a]
            z[I]+=v*f[b]
            row=np.zeros(27,dtype='i2')
            row[:24]=(y+z)//2
            row[24+p]=s
            row[24+q]=t
            coords.append(row); parents.append(np.stack((y,z)))
    A=np.array(coords)
    lookup={r.tobytes():int(i) for i,r in enumerate(X['shell'])}
    E=np.array([[lookup[y.tobytes()],lookup[z.tobytes()]] for y,z in parents],dtype='i4')
    omit=np.unique(E)
    poles=np.array([[x,y,z] for x in (-8,0,8) for y in (-8,0,8) for z in (-8,0,8)
                    if sum(t!=0 for t in (x,y,z))==2],dtype='i2')
    new=np.r_[A,np.pad(poles,((0,0),(24,0)))]
    count=196560-len(omit)+len(new)
    print('full count',count,'selected sites',int((chosen>=0).sum()),
          'midpoint substitutions',len(A),len(omit),flush=True)
    np.savez_compressed(args.output,a=new,b=np.zeros_like(new),owners=E,omit=omit,radicand=2,count=count,
                        chosen=chosen,chart=args.chart,label=args.label)
    src=Path(__file__).resolve().parents[1]/'26-27-network-fold-20261204'/'verify.py'
    tag=importlib.util.spec_from_file_location('trio_verify',src)
    mod=importlib.util.module_from_spec(tag);tag.loader.exec_module(mod)
    mod.verify(args.output)


if __name__=='__main__':
    main()
