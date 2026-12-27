"""Reconstruct and check a 35D exchange using only Python 3.10+."""
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / 'dim34-38-signed-support-extensions'
proof = run_path(str(PARENT / 'verify.py'))
require = proof['require']


def reciprocal(stars):
    edges = {(c, i) for c, *leaves in stars for i in leaves}
    require(len(edges) == 4*len(stars), 'repeated directed incidence')
    return sum(i < j and (j, i) in edges for i, j in edges)


def rebuild(change):
    original = json.loads((PARENT / 'd35.json').read_text())
    old = proof['verify'](35, original)
    require(old['lower_bound'] == 456468 and reciprocal(original['stars']) == 50,
            'starting construction')
    full = set(original['full'])
    remove, add = change['remove'], change['add']
    require(len(set(remove)) == len(remove) == len(add) == len(set(add)),
            'exchange size')
    require(set(remove) <= full and full.isdisjoint(add), 'exchanged supports')
    final = dict(original, full=sorted((full - set(remove)) | set(add)), stars=change['stars'])
    return final


def verify(change):
    final = rebuild(change)
    record = proof['verify'](35, final)
    pairs = reciprocal(final['stars'])
    require(record['root_edges'] == 595 - 4*len(final['stars']) + pairs, 'root count')
    record['comparison'] = 456468
    record['gain'] = record['lower_bound'] - record['comparison']
    require(record['gain'] == 4*(pairs-50) > 0, 'reciprocal pairs')
    return record


def main():
    result = verify(json.loads((HERE / 'exchange.json').read_text()))
    require([result] == json.loads((HERE / 'claims.json').read_text()), 'ledger')
    print(f"PASS 35D  {result['lower_bound']:,} points  (+{result['gain']})")


if __name__ == '__main__':
    main()
