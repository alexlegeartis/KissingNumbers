"""Recompute the 94D lower bounds. Uses the earlier certificates in sibling directories."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from subprocess import check_output
import json
import sys
import e6
import saturation

if not __debug__:
    raise SystemExit('Turn on Python assertions')
ROOT = Path(__file__).resolve().parent
PARENTS = ROOT.parent
ROWS = PARENTS/'dim89-96-heads-and-rows'
PARITY = PARENTS/'dim94-96-dodecacode-parity'
OUTER = PARENTS/'dim92-96-shifted-dodecacode-outer-extension'


def load(path):
    return json.loads(path.read_text())


def module(path, script='verify.py'):
    spec = spec_from_file_location(path.name, path/script)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def select(rows):
    (row,) = [r for r in rows if r['dimension'] == 94]
    return row


def run():
    data = load(ROOT/'heads94.json')
    assert e6.build() == data
    dense = e6.check(data)
    print('94D  72 = 24 + 24 + 24, 828 same-colour and 1728 cross-colour pairs')
    z8 = module(PARENTS/'dim88-96-z8-golay'/'source', 'replay.py')
    _, proof = z8.verify_z8(load(OUTER/'z8_generator.json'))
    assert proof['z8_words'] == 8**12
    assert proof['octads_checked'] == 759
    assert proof['z4_words_enumerated'] == 4**12
    print('94D  Z8 source, 16777216 Z4 words and 759 octads checked')
    assert dense == 72*8**10
    print('94D  dense alone', dense)

    # Rebuild the older 1064 modes and their phase shifts independently of
    # every later augmentation. They are supported entirely on ordinary rows.
    text = check_output([sys.executable, '-B', 'verify_shifted.py'], cwd=OUTER, text=True)
    lines = [s.split() for s in text.splitlines()]
    assert any(line[:3] == ['3', '1064', '143'] for line in lines)
    body = 1064*4096*256
    assert any(line[:2] == ['94', str(body)] for line in lines)
    print('94D  dense and shifted dodecacode', dense+body)

    # Only the 94D part of the last two parent deltas is needed. The
    # unchanged sparse pairs in earlier layers are inherited.
    r = module(ROWS)
    r.read_inputs(None)
    old = r.load('dim94-95-e6-e7-head-exchange/gram_dominated68/candidate.json')['selected']
    r.check_heads()
    assert len(old) == 68 and {tuple(h['head']) for h in old} <= e6.roots()
    base = select(r.load('dim94-95-mixed-tetrad-axis-sign-fibres/claims.json')['claims'])['lower_bound']
    change = r.large(94)
    row = select(load(ROWS/'claims.json'))
    assert all(row[k] == v for k, v in change.items())
    assert row['base'] == base
    assert row['lower_bound'] == base + change['added'] - change['removed']
    # e6.check has tested every head against the same physical bounds as
    # r.check_heads. Body alphabets, squared norms and all stock are fixed.
    parity = module(PARITY)
    latest = parity.replay()
    assert latest == load(PARITY/'claims.json')
    top = select(latest)
    assert top['comparison'] == row['lower_bound']
    assert top['gain'] == 1017 * 4096
    old_total = top['lower_bound']
    sparse = old_total - len(old)*8**10
    assert old_total == 74157083896 and sparse == 1142639864
    total = dense+sparse
    print('94D  inherited sparse stock', sparse, 'including the shifted layer')
    print('94D  total', total, 'gain', total-old_total)
    return dict(dimension=94, comparison=old_total, dense=dense, shifted=body,
                with_shifted=dense+body, sparse_including_shifted=sparse,
                lower_bound=total, gain=total-old_total)


if __name__ == '__main__':
    assert run() == load(ROOT/'claims.json')
    saturation.check()
    print('PASS 94D transversal, shifted modes and sparse transfer')
