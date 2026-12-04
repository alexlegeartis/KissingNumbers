#!/usr/bin/env python3
"""Generate and audit the complete orbit list, then run the exact checker."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess


def representatives():
    # Applying coordinate permutations and independent sign flips gives every
    # symmetry of the sign cube. Each hole set is counted at most once.
    seen = set()
    reps = []
    perms = []
    for p in itertools.permutations(range(5)):
        perms.append(tuple(sum(((v >> p[j]) & 1) << j for j in range(5)) for v in range(32)))
    for h in itertools.combinations(range(32),5):
        if h in seen:
            continue
        reps.append(h)
        for perm in perms:
            image = [perm[q] for q in h]
            for translation in range(32):
                seen.add(tuple(sorted(v ^ translation for v in image)))
    assert len(seen) == 201376 and len(reps) == 131
    return reps


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('blocks', type=Path, help='upstream version2/certificates/data/d26_blocks.json')
    parser.add_argument('--checker', type=Path, default=Path(__file__).with_name('check'))
    parser.add_argument('--budget',type=int,default=30000)
    opts = parser.parse_args()
    binary = str(opts.checker.resolve())
    data = opts.blocks.read_bytes()
    assert hashlib.sha256(data).hexdigest() == '5018425664146ee2ace418021537b8b13863fc57c7dc64376ab6f9e811aa5162'
    rows = json.loads(data)['template_numerators_and_denominators']
    payload = '\n'.join(['26'] + [' '.join(map(str,row)) for row in rows])+'\n'
    subprocess.run([binary, '--control'],input=payload,text=True,check=True)
    reps = representatives()
    # Different branch orders shorten a few searches. They leave the covering
    # argument and strict rejection test unchanged.
    strategies = {
        (0,3,5,9,30): ['--holes'],
        (0,3,5,24,30): ['--holes'],
        (0,3,5,25,30): ['--probe','--coarse'],
    }
    unresolved=[]
    total=0
    for h in reps:
        inp=' '.join(map(str,h))+'\n'
        flags=strategies.get(h,[])
        r=subprocess.run([binary,str(opts.budget),*flags],input=inp,text=True,capture_output=True,check=True)
        bits,status,count=r.stdout.split()
        assert int(bits,16) == ((1<<32)-1) ^ sum(1<<q for q in h)
        print(*h,status,count,*flags,flush=True)
        total+=int(count)
        if status=='open':unresolved.append(h)
    print('Excluded',len(reps)-len(unresolved),'of',len(reps),'across',total,'nodes. Unresolved:',unresolved)
    if unresolved:raise SystemExit(1)

if __name__=='__main__':main()
