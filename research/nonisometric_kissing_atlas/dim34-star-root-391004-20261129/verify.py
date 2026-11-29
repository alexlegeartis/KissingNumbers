#!/usr/bin/env python3
"""Exact construction and a non-isometry witness, using the repository's layer checks."""
from collections import Counter
from copy import deepcopy
from fractions import Fraction
from hashlib import sha1
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory
import importlib.util
import json
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
base_dir = ROOT / "verifications/improved/dim32-35-signed-layers/rotated34"
old_dir = ROOT / "verifications/improved/dim34-octad-switches"

def load_pin(path, want):
    b = path.read_bytes()
    got = sha1(b"blob " + str(len(b)).encode() + b"\0" + b).hexdigest()
    assert got == want, (path, got)
    return json.loads(b)

def imported(module, path):
    spec = importlib.util.spec_from_file_location(module, path)
    z = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(z)
    return z

def rawstar(center, leaves, signs):
    assert len(leaves) == len(signs) == 4 and len(set([center, *leaves])) == 5
    assert all(type(x) is int and 0 <= x < 34 for x in [center, *leaves])
    assert all(x in (-1, 1) for x in signs)
    q = [0]*34
    q[center] = 4
    for j,s in zip(leaves, signs):
        q[j] = 2*s
    return q

def build():
    base = load_pin(base_dir/"certificate.json", "6a9e1b95d6813dcf23dd72edfe24c16b8a536f56")
    oldw = load_pin(old_dir/"witness.json", "3c7b7771e3b00858916f22c0103b96feb2c16acd")
    for i, before, after in oldw["octads"]:
        assert base["full_even_supports"][i] == sum(1<<j for j in before)
        base["full_even_supports"][i] = sum(1<<j for j in after)
    s0=[]
    for (center,*leaves), par in oldw["stars"]:
        for signs in product((-1,1),repeat=4):
            if signs.count(-1)%2 != par:
                continue
            q=rawstar(center, leaves, signs)
            s0.extend([q,[-x for x in q]])
    s1=[]
    w=json.loads((HERE/"witness.json").read_text())
    assert w["dimension"]==34 and w["points"]==391004
    for center, leaves, signs in w["stars_antipodal_representatives"]:
        q=rawstar(center, leaves, signs)
        s1.extend([q,[-x for x in q]])
    assert len(s0)==112 and len(s1)==160

    H=np.array(base["heavy_numerators_over_85"],dtype="i8")
    hs=[]
    def finish(s):
        r=[];excluded=[]
        S=np.array(s,dtype="i8")
        for i,j in combinations(range(34),2):
            for p in (-1,1):
                q=np.zeros(34,dtype="i8");q[i]=4;q[j]=4*p
                if max(abs(S@q))>16 or max(abs(H@q))>1700:
                    excluded.append([i,j,p])
                else:
                    r.extend([q,-q])
        v=deepcopy(base)
        v.update(stars=s,removed_root_lines=excluded)
        v["counts"].update(stars=len(s),roots=len(r))
        v["points"]=sum(v["counts"].values())
        assert v["points"]==391004
        # Each mixed heavy/ordinary unordered pair arises exactly once here.
        # Any ordinary-ordinary integer-scale dot is divisible by 425 squared.
        g=129200
        assert g % (425**2) != 0 and Fraction(g,v["squared_norm"]) == Fraction(19,850)
        hist=Counter((1700*(H@np.vstack([S,r]).T)).ravel().tolist())
        return v,len(excluded),hist[g]
    v0,l0,h0=finish(s0); v1,l1,h1=finish(s1)
    assert (l0,l1,h0,h1)==(46,70,0,8)
    assert v0["counts"]["roots"]==2152 and v1["counts"]["roots"]==2104
    check=imported("layer_symbolic",base_dir/"verify.py")
    full=imported("layer_expanded",base_dir/"verify_coordinates.py")
    with TemporaryDirectory() as p:
        for app, v, l in (("old",v0,l0),("new",v1,l1)):
            x=Path(p)/f"{app}.json"
            x.write_text(json.dumps(v,sort_keys=True)+"\n")
            a=check.verify(x,expected_points=391004,expected_stars=len(v["stars"]),expected_lines=l)
            assert a["all_checks_pass"]
            b=full.verify(x,expected_points=391004,expected_lines=l)
            assert b["all_checks_pass"]
    print("Both codes exact: 391004. New code has eight additional unordered pairs of dot 19/850.")

if __name__=="__main__":
    build()
