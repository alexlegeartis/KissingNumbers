"""Write the unnormalized 38D coordinates. See README.md for the two head units."""
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path
from struct import Struct
import sys

proof = run_path(str(Path(__file__).resolve().with_name('verify.py')))
PARTS, original, prior = proof['PARTS'], proof['original'], proof['prior']


def points(sign_code=proof['sign_code'], square=prior['SQUARE'], line=None):
    data = json.loads((prior['PARENT'] / 'dense.json').read_text())
    words = original['span'](data['generators'])
    for offset, u, v in square:
        for w in words:
            yield [1 - 2*(((w ^ offset) >> j) & 1) for j in range(36)] + [u, v]

    if line is None:
        line = [j for h in PARTS for j in range(36) if (h >> j) & 1] + [1]
    order = list(line) + [j for j in range(38) if j not in line]
    for octad in sorted(original['supports'](38, original['supports40']())):
        for w in range(128):
            row = [0]*38
            signs = w | ((w.bit_count() & 1) << 7)
            for i, j in enumerate(octad):
                row[order[j]] = 1 - 2*((signs >> i) & 1)
            yield row

    for a, b in combinations(range(38), 2):
        for x, y in product((-2, 2), repeat=2):
            row = [0]*38
            row[a], row[b] = x, y
            yield row

    for w in sign_code():
        row = [0]*38
        for i, j in enumerate(line):
            row[j] = 1 - 2*((w >> i) & 1)
        yield row


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: python export.py points38.bin')
    pack = Struct('38b').pack
    with Path(sys.argv[1]).open('wb') as out:
        for point in points():
            out.write(pack(*point))
