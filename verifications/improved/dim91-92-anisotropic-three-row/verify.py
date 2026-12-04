"""Independent exact replay of the anisotropic increment; old-old validity is inherited."""
from hashlib import sha1
from itertools import combinations, product
from pathlib import Path
import json, runpy

def require(condition, message="certificate inequality failed"):
    if not condition:
        raise ValueError(message)

HERE = Path(__file__).resolve().parent
OLDER = "dim91-93-nonsteiner-triality-append/"
TRANSFER = "dim91-93-triality-matching-transfer/"
def pin(relative, blob):
    p = HERE.parent / relative
    b = p.read_bytes()
    require(sha1(f"blob {len(b)}\0".encode()+b).hexdigest() == blob, relative)
    return b
def rows(b):
    return [tuple(map(int, s.split())) for s in b.splitlines() if s.strip()]
def index(mask):
    return {j for j in range(24) if mask >> j & 1}
I = json.loads(pin(TRANSFER+"selection.json","0e2f71d7a6f2acaddc5a7a100e977958cb38dd8b"))
pin(TRANSFER+"supports.py","5159d6358b4da75a7bfd0156de308aae3b5942a1")
H = runpy.run_path(str(HERE.parent/TRANSFER/"supports.py"))["hanani"](8)
require(len(H) == 385)
T = [t for h in H for t in combinations(h,3)]
require(len(T)==len(set(T)) and set(T)==set(combinations(range(22),3)))
old = [{i:2 for i in h} for h in H]
old += [{i:k%2 for i in H[k//2]} for k in I["append_flat_modes"]]
require(len(old) == 1081)
for j,a,k in rows(pin("dim91-93-complementary-parity-steiner-append/witness.txt",
                       "2e45590698345e98e54e67061daf085cad887899")):
    require(index(a)==set(H[j]) and 0<k<15)
    for t in (0,1):
        old.append({i:(k>>s&1)^t for s,i in enumerate(H[j])})
for a,b,c in rows(pin(OLDER+"witness.txt","15fc57d3dbe80a80b14d465d06f6241088084ed9")):
    require(not (a&b or a&c or b&c) and (a|b|c).bit_count()==4)
    old.append({i:t for t,m in enumerate((b,c,a)) for i in index(m)})
require(len(old)==1135 and len({tuple(sorted(v.items())) for v in old})==len(old))
f = json.loads(pin("dim91-93-flat-parity-extensions/flat_supports.json",
                   "b1112ec5baa8c6b3619f7b4215d8769c16c1c94c"))
flat = [{i:int(i in index(t)) for i in index(h)} for k in ("six","seven")
         for h,p in f[k] for t in (p,h^p)]
flat = [flat[i] for i in I["keep_old"]]
require(len(flat)==16 and all(len(h)==7 and min(h)>=0 for h in flat))
matching = [index(h) for h,_ in rows(pin("dim89-mixed-matching-rows/witness.txt",
                                      "bae0e9fa8bc696ef5c23e0cc6e81fdd1be856adb"))]
matching = [{j-2 for j in matching[i]} for i in I["append_matching"]]
require(len(matching)==916 and all(min(h)>=0 for h in matching))
base = json.loads(pin(OLDER+"claims.json","36a5c26324daf7ca6943af71622a410394ba8369"))

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
pos = tuple(product((-1,1),repeat=4))
F = [tuple(sorted(v for v in pos if v[0]==1 and sum(x<0 for x in v)%2==t))
     for t in (0,1)]
F.append(tuple(tuple(2*int(i==j) for i in range(4)) for j in range(4)))
root = [tuple(a if j==k else b if j==l else 0 for j in range(4))
        for k,l in combinations(range(4),2) for a,b in product((-1,1),repeat=2)]
golay = [tuple(2*x for x in y) for y in root]
scale_plain_matches = root # multiply by sqrt(2) for a physical matching symbol
for t,x in enumerate(F):
    require(len(x)==4 and all(dot(v,v)==4 for v in x))
    require(all(dot(v,w)==0 for v,w in combinations(x,2)))
    require(all(abs(dot(v,w))<=2 for s,y in enumerate(F) if s!=t for v in x for w in y))
    require(all(abs(dot(v,w))<=2 for v in x for w in root+scale_plain_matches))
    require(all(abs(dot(v,w))<=4 for v in x for w in golay))
modes = []
for line in rows((HERE/"witness.txt").read_bytes()):
    require(len(line)==9)
    q,z,a=line[:3],line[3:6],line[6:]
    require(tuple(sorted(set(q)))==q and all(0<=i<22 for i in q))
    require(all(t in range(3) for t in z) and sorted(a)==[1,2,2])
    modes.append(dict(zip(q, zip(z,a))))
require(len(modes)==17)
n=9
require(1**2+2**2+2**2==n)
def cap(m, v):
    return sum(a*(2 if v[i]==t else 1) for i,(t,a) in m.items() if i in v)
for m in modes:
    require(all(cap(m,v)**2<=4*n for v in old))
    require(all(cap(m,v)**2<=n*len(v) for v in flat))
    require(all(2*sum(a for i,(_,a) in m.items() if i in v)**2<=n*len(v)
                for v in matching))
    require(all(2*a*a<=n for _,a in m.values()))
    require((4*sum(a for _,a in m.values()))**2<=80*n)
for m,v in combinations(modes,2):
    require(sum(a*v[i][1]*(2 if v[i][0]==t else 1)
                for i,(t,a) in m.items() if i in v)<=n)
# Verify each literal same-mode Gram test; coordinate rays remain unnormalised.
axes=[(x,y,x^y) for x,y in product(range(4),repeat=2)]
signs=[s for s in product((-1,1),repeat=3) if s.count(-1)%2==0]
for m in modes:
    v=[tuple(a*s[i]*y for i,(t,a) in enumerate(m.values()) for y in F[t][w[i]])
       for w in axes for s in signs]
    require(len(v)==len(set(v))==64)
    require(all(dot(x,x)==4*n for x in v))
    require(all(dot(x,y)<=2*n for x,y in combinations(v,2)))
gain=64*len(modes)
out={"modes":len(modes),"points_per_mode":64,"claims":[]}
for r in base["claims"]:
    if r["dimension"] not in (91,92):
        continue
    out["claims"].append({"dimension":r["dimension"],"previous":r["lower_bound"],"gain":gain,
                          "lower_bound":r["lower_bound"]+gain})
require(out==json.loads((HERE/"claims.json").read_bytes()))
print(json.dumps(out,indent=2))
