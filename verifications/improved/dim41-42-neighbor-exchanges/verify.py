"""Reconstruct the projected 41D and 42D sections and verify the integer exchanges."""
import argparse
import ctypes
import importlib.util
import json
import subprocess
import tempfile
from hashlib import sha256
from math import isqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / 'dim41-45-coupled-exchanges'
spec = importlib.util.spec_from_file_location('coupled', PARENT/'verify.py')
coupled = importlib.util.module_from_spec(spec)
spec.loader.exec_module(coupled)
old = coupled.old
BASE = {41: 1460103, 42: 1991475}


def ptr(a):
    assert a.flags.c_contiguous
    return ctypes.c_void_p(a.ctypes.data)


def plane(h):
    # The eight head entries lie in an orthogonal two-dimensional frame.
    assert np.array_equal(h, h[:, [0,0,2,2,0,0,0,0]] * [1,1,1,-1,1,1,1,-1])
    return h[:, [0,2]]


def verify(dim, data, args, lib, folder, comparison):
    g,c,r,w,h = (data[key].astype(np.int64)
                 for key in ('gram','residues','radii','populations','heads'))
    scale = int(data['denominator'])
    assert scale == 24 and len(w) == 184 and not len(data['tiny_bodies'])
    metric = np.zeros((dim, dim), np.int64)
    metric[:40,:40] = g
    metric[40:,40:] = np.diag([6] if dim == 41 else [18,6])
    if dim == 41:
        heads, indices = coupled.projection(g,c,r,h,scale)
        (_, x), = old.shells(41,g,3,3,{38: (c[38],12,int(w[38]))},args)
        fixed = np.column_stack((x, np.zeros(len(x),np.int64)))
        assert len(fixed) == 495
    else:
        indices = np.arange(len(w))
        heads = plane(h)
        fixed = np.column_stack((np.zeros((6,40),np.int64),plane(data['pure'].astype(np.int64))))
    base = int(w[indices].sum()) + len(fixed)
    assert base == {41: 1460064, 42: 1991475}[dim]

    with np.load(folder/f'delta{dim}.npz', allow_pickle=False) as patch:
        groups = old.bounded(patch['groups'],len(c)-1)
        removed = old.bounded(patch['remove'],32767)
        new = old.bounded(patch['rays'],10**12)
    assert removed.shape == (len(groups),40) and groups.ndim == 1
    assert np.isin(groups, indices).all() and new.shape == (len(new),dim)
    rays = np.ascontiguousarray(np.vstack((new,fixed)),dtype=np.int64)
    assert len(rays)<50000 and np.abs(metric).max()<=100
    forms = rays @ metric
    assert np.abs(forms).max()<=10**14
    norms = (forms.astype(object)*rays).sum(1)
    assert min(norms)>0
    old.pairwise(fixed, metric)
    roots = np.array([isqrt(t*10**8) for t in norms],np.int64)
    assert lib.mutual(dim,len(rays),len(new),ptr(forms),ptr(rays),ptr(roots),args.workers) == 0

    # Short forms are obtained by flooring every entry of the full
    # body form divided by step. A discarded remainder is < step.
    body = forms[:,:40].copy()
    step = int(np.abs(body).max())//20000+1
    small = (body//step).astype(np.int16)
    assert np.abs(small).max() <= 20000
    jobs = {j: (c[j],int(r[j]),int(w[j])) for j in indices}
    checked = 0
    # Both replays use the same rank-40 body metric and shell cache.
    for j,x in old.shells(41,g,3,3,jobs,args):
        x = coupled.retain(x, removed[groups == j])
        checked += len(x)
        if not len(x):
            continue
        x = np.ascontiguousarray(x,dtype=np.int16)
        mx = int(np.abs(x.astype(np.int32)).max())
        assert 40*mx*20000 < 2**31 and 40*mx*10**14 < 2**63
        h = heads[j].astype(object)
        length = 3*scale**2*int(r[j])+h@metric[40:,40:]@h
        offset = forms[:,40:].astype(object)@h
        limit = np.array([(isqrt(t*length)-2*z)//(2*scale)
                          for t,z in zip(norms,offset)],np.int64)
        coarse = (limit-40*mx*step)//step
        bad = lib.family(len(rays),len(x),ptr(body),ptr(small),ptr(x),
                         ptr(limit),ptr(coarse),args.workers)
        assert not bad, (dim,j,bad)
    assert checked == base-len(fixed)-len(removed)
    n = checked+len(rays)
    result = dict(dimension=dim, parent=base, removed=len(removed), inserted=len(new),
                  comparison=comparison, lower_bound=n, gain=n-comparison)
    assert n>comparison and result in json.loads((folder/'claims.json').read_text())
    print(f'{dim}D verified {n:,} points (+{n-comparison:,})',flush=True)


def main(folder=HERE, bounds=BASE, description=__doc__):
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('dimensions',nargs='*',type=int)
    parser.add_argument('--cache')
    parser.add_argument('--cxx',default='g++')
    parser.add_argument('--workers',type=int,default=8)
    args = parser.parse_args()
    assert args.workers>0
    source = old.AFF/'configuration_42.npz'
    pin = '3aefb185461e52af9de83eace3b44b7f2f11171ada39da821a2fcb55b4a85713'
    assert sha256(source.read_bytes()).hexdigest()==pin
    with tempfile.TemporaryDirectory() as tmp, np.load(source,allow_pickle=False) as data:
        binary = Path(tmp)/'check.so'
        subprocess.run([args.cxx,'-O3','-march=native','-std=c++17','-fPIC','-fopenmp',
                        '-shared',str(HERE/'check.cpp'),'-o',str(binary)],check=True)
        lib = ctypes.CDLL(str(binary))
        for dim in args.dimensions or bounds:
            assert dim in bounds
            verify(dim,data,args,lib,folder,bounds[dim])


if __name__ == '__main__':
    main()
