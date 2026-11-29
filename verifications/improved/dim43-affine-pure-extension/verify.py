"""Exact extension check for the pinned 43-dimensional affine code."""
import hashlib
import json
from math import isqrt
from pathlib import Path

import numpy as np

root = Path(__file__).resolve().parent
cert = json.loads((root / "certificate.json").read_text())
path = root / cert["parent_npz"]
raw = path.read_bytes()
blob = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
assert blob == cert["parent_git_blob"], "unexpected parent archive"
v = tuple(cert["new_pure_head"])
num, den = cert["strict_upper_bound"]
assert (num, den) == (12, 25)
assert len(v) == 3 and any(v)


def norm2(x):
    return sum(a*a for a in x)


def check(z, d, body_sq):
    z = tuple(map(int, z))
    prod = sum(a*b for a, b in zip(v, z))
    denominator = norm2(v)*(norm2(z) + body_sq*d*d)
    assert denominator > 0
    if prod > 0:
        assert den*prod < num*isqrt(denominator), (z, d, body_sq)


with np.load(path, allow_pickle=False) as a:
    full_radii = a["radii"]
    for h, r in zip(a["heads"], full_radii, strict=True):
        check(h, int(a["denominator"]), int(r))
    for h in a["tiny_heads"]:
        check(h, int(a["tiny_denominator"]), 10)
    for h in a["pure"]:
        check(h, 1, 0)
    assert len(full_radii) == 119
    assert len(a["tiny_heads"]) == len(a["tiny_bodies"]) == 3165
    assert len(a["pure"]) == 3
    old = sum(map(int, a["populations"])) + len(a["tiny_bodies"]) + len(a["pure"])
    assert old == cert["old_size"] == 2921073
    assert old + 1 == cert["new_size"] == 2921074

print(f"PASS: 3,287 exact projection checks; {old + 1:,} points")
