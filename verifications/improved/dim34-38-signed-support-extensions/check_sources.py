"""Optional replay of the starting code, coordinate choices and exchanges."""
import json
from runpy import run_path

from verify import BASE, HERE, axes, expand, require


def main():
    generator = HERE.parent / 'dim37-38-qr-merge' / 'supports37.py'
    source = set(run_path(str(generator))['supports']())
    require(len(source) == 2742, 'projective code size')
    records = json.loads((HERE / 'sources.json').read_text())
    require([r['dimension'] for r in records] == list(BASE), 'source dimensions')
    for record in records:
        d = record['dimension']
        data = json.loads((HERE / f'd{d}.json').read_text())
        rows = {tuple(map(abs, row)) for row, _ in data['dense']}
        if d in (34, 35):
            parent = 'dim33-38-joint-sign-exchanges' if d == 34 else 'dim35-37-octad-rebuild'
            previous = json.loads((HERE.parent / parent / f'd{d}.json').read_text())
            initial = set(previous['full'])
            require(previous['dense'] == data['dense'], 'preserved dense layer')
            partial = [row for family in data['half'] for row in expand(family, d)]
            require(sorted(previous['partial']) == sorted(partial), 'preserved partial layer')
        else:
            slots = record['permutation']
            require(sorted(slots) == list(range(d)), 'permutation')
            # The source has no bits on axes 36 and above.
            permuted = {sum(1 << i for i, j in enumerate(slots) if u >> j & 1) for u in source}
            require(all(u.bit_count() == 8 for u in permuted), 'input weight')
            initial = {u for u in permuted if all(sum(r[i] for i in axes(u)) <= 8 for r in rows)}
        final = set(data['full'])
        removed, inserted = initial - final, final - initial
        require(len(initial) == record['compatible'] and len(removed) == record['removed']
                and len(inserted) == record['inserted'], 'exchange counts')
        if d >= 37:
            counts = [sum(u >> i & 1 for u in final) for i, j in enumerate(slots) if j >= 36]
            require(counts == record['extra_axis_counts'], 'new coordinate counts')
        print(f'PASS {d}D  {len(initial)} - {len(removed)} + {len(inserted)} = {len(final)}')


if __name__ == '__main__':
    main()
