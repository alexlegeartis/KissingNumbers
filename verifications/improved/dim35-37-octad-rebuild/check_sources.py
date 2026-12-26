"""Optional replay of the starting support codes and their exchanges."""
import json
from runpy import run_path

from verify import HERE, axes, require


def initial_supports(d):
    if d == 35:
        public = HERE.parent / 'dim32-35-signed-layers' / 'source' / 'public'
        lines = (public / 'a35.8.8.2202H').read_text().splitlines()
        return {int(line, 16) for line in lines[1:] if line.strip()}
    source = HERE.parent / 'dim37-38-qr-merge' / 'supports37.py'
    return set(run_path(str(source))['supports']())


def main():
    records = json.loads((HERE / 'sources.json').read_text())
    require([r['dimension'] for r in records] == [35, 36, 37], 'dimensions')
    for record in records:
        d = record['dimension']
        data = json.loads((HERE / f'd{d}.json').read_text())
        rows = {tuple(map(abs, row)) for row, _ in data['dense']}
        source = initial_supports(d)
        require(len(source) == (2202 if d == 35 else 2742), 'input size')
        slots = record['permutation']
        require(sorted(slots) == list(range(d)), 'permutation')
        # Original axis 36 is empty on the projective code in dimension 37.
        permuted = {sum(1 << i for i, j in enumerate(slots) if u >> j & 1) for u in source}
        require(all(u.bit_count() == 8 for u in permuted), 'input support')
        initial = {u for u in permuted if all(sum(r[i] for i in axes(u)) <= 8 for r in rows)}
        final = set(data['full'])
        removed, inserted = initial - final, final - initial
        require(len(initial) == record['compatible'] and len(removed) == record['removed']
                and len(inserted) == record['inserted'], 'exchange counts')
        if d == 37:
            require(sum(u >> slots.index(36) & 1 for u in final) == 230, 'extra axis')
        print(f'PASS {d}D  {len(initial)} - {len(removed)} + {len(inserted)} = {len(final)}')


if __name__ == '__main__':
    main()
