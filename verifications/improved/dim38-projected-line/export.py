"""Export the 38D packing as unnormalized rows of 38 signed bytes."""
from pathlib import Path
from runpy import run_path
from struct import Struct
import sys

from verify import LINE, PARENT, SQUARE, sign_code


def points():
    parent = run_path(str(PARENT / 'export.py'))
    yield from parent['points'](sign_code, SQUARE, LINE)


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: python export.py points38.bin')
    pack = Struct('38b').pack
    with Path(sys.argv[1]).open('xb') as out:
        for point in points():
            out.write(pack(*point))
