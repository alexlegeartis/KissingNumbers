#!/usr/bin/env python3
"""Verify the joint E8 exchanges in 33–35D by exact distances."""
from functools import partial
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / 'dim33-35-e8-flexible-triangles' / 'verify.py'))
REFERENCE = {33: 442754, 34: 457038, 35: 486564}
require = BASE['require']
read_words = partial(BASE['read_words'], here=HERE)
verify = partial(BASE['verify'], here=HERE, reference=REFERENCE)


if __name__ == '__main__':
    BASE['main'](HERE, REFERENCE, __doc__)
