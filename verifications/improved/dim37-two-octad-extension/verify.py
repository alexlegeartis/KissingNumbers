"""Rebuild the 37-dimensional exchange and check every layer in integers."""
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / 'dim34-38-signed-support-extensions'
proof = run_path(str(PARENT / 'verify.py'))
require = proof['require']


def reciprocal(stars):
    edges = {(c, j) for c, *leaves in stars for j in leaves}
    require(len(edges) == 4*len(stars), 'directed incidences')
    return sum(c < j and (j, c) in edges for c, j in edges)


def verify(change):
    original = json.loads((PARENT / 'd37.json').read_text())
    previous = proof['verify'](37, original)
    require(previous['lower_bound'] == 601108, 'parent')
    old = set(original['full'])
    remove, add = map(set, (change['remove'], change['add']))
    require(len(remove) == len(change['remove']) and len(add) == len(change['add']),
            'duplicate mask')
    require(remove <= old and old.isdisjoint(add), 'support difference')
    new = dict(original, full=sorted((old - remove) | add), stars=change['stars'])
    result = proof['verify'](37, new)
    result['comparison'] = previous['lower_bound']
    result['gain'] = result['lower_bound'] - result['comparison']
    extra_pairs = reciprocal(new['stars']) - reciprocal(original['stars'])
    require(result['gain'] == 128*(len(add)-len(remove)) + 4*extra_pairs > 0, 'gain')
    return result


def main():
    result = verify(json.loads((HERE / 'exchange.json').read_text()))
    require([result] == json.loads((HERE / 'claims.json').read_text()), 'ledger')
    print(f"PASS 37D  {result['lower_bound']:,} points  (+{result['gain']:,})")


if __name__ == '__main__':
    main()
