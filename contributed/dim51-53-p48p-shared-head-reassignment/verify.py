"""Independent exact verification of the specified sparse split-lift witness.

No search, shell enumeration, imports of campaign code, or public extra fields.
All numerical matrix arithmetic is signed int64 after explicit range checks.
"""
import os
for variable in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[variable] = '1'
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
WITNESS_SHA = '8c73ca997f67276d72264b837a402f50ad9fb5e6e0c0b8eabc8d8036ddde0fce'
GRAM_FILE_SHA = '01a5d107e4424092e5300e201592aaff62804ee27eeb1d23b6e516249897d3e1'

def require(condition, message):
    if not condition:
        raise ValueError(message)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def integral(a, shape=None, limit=64):
    a = np.asarray(a)
    require(a.dtype.kind in 'iu', 'noninteger array')
    require(shape is None or a.shape == shape, 'array shape')
    require(a.size > 0 and int(a.min()) >= -limit and int(a.max()) <= limit, 'array range')
    return a.astype(np.int64)

def norm_six(a, gram):
    require(np.all(np.sum((a @ gram) * a, axis=1) == 6), 'head norm not six')

def cap_two(a, gram):
    """Check each strict lower-triangle pair once, with <=128-row blocks."""
    norm_six(a, gram)
    total = 0
    maximum = -6
    for start in range(0, len(a), 128):
        end = min(start + 128, len(a))
        p = (a[start:end] @ gram) @ a[:end].T
        for offset in range(end - start):
            prior = start + offset
            if prior:
                maximum = max(maximum, int(p[offset, :prior].max()))
                require(np.all(p[offset, :prior] <= 2), 'class cap violation')
                total += prior
    require(total == len(a) * (len(a)-1)//2, 'pair coverage')
    return {'pairs': total, 'maximum': maximum}

def packed(a):
    require(np.max(np.abs(a)) <= 32767, 'packing overflow')
    return [row.tobytes() for row in a.astype('<i2')]

def tails_valid(tails, metric, dimension, lines):
    require(np.array_equal(metric, np.eye(dimension, dtype=np.int64)), 'unexpected tail metric')
    require(tails.shape == (lines, dimension), 'tail shape')
    h = tails @ metric @ tails.T
    require(np.all(np.diag(h) == 2), 'tail norm')
    mask = ~np.eye(lines, dtype=bool)
    require(np.all(np.abs(h[mask]) <= 1), 'tail separation')
    # The identity metric proves positive definiteness without numerical tests.

def expect_failure(f):
    try:
        f()
    except ValueError:
        return True
    raise AssertionError('negative control accepted')

def run():
    started = time.monotonic()
    raw = DATA / 'kr.npz'
    gram_path = DATA / 'p48p_gram.npy'
    require(sha(raw) == WITNESS_SHA, 'wrong public witness hash')
    require(sha(gram_path) == GRAM_FILE_SHA, 'wrong archival Gram file hash')
    z = np.load(raw, allow_pickle=False)
    g = integral(z['gram'], (48, 48))
    archival = integral(np.load(gram_path, allow_pickle=False), (48, 48))
    require(np.array_equal(g, archival), 'Gram mismatch')
    require(np.array_equal(g, g.T), 'nonsymmetric metric')
    x = integral(z['local'])
    require(x.ndim == 2 and x.shape[1] == 48, 'class shape')
    # Any relevant dot computation is at most 48^2*64^3=603979776
    # in absolute value. Triple matrix products have this same bound.
    # No floating-point operations are used in geometric checks.
    class_check = cap_two(x, g)
    moves_path = DATA / 'edits.json'
    require(sha(moves_path) == 'f6f2332834de6c7239b73855c4ce373a5d67dccf1d90fee9957e4875e9037c8d', 'wrong edits hash')
    moves = json.loads(moves_path.read_text())
    require(set(moves) == {'51', '52', '53'}, 'dimension keys')
    controls = {
        'duplicate_pair_rejected': expect_failure(lambda: cap_two(x[[0,0]], g)),
        'floating_input_rejected': expect_failure(lambda: integral(np.ones((1,48)))),
        'antipodal_pair_allowed': cap_two(np.stack((x[0], -x[0])), g)['maximum'] == -6,
        'wrong_gram_comparison_rejected': expect_failure(lambda: require(np.array_equal(g+np.eye(48,dtype=np.int64), archival), 'mismatch')),
    }
    output = {}
    for d, public in ((51, 52514771), (52, 52613424), (53, 52744707)):
        ts = integral(z[str(d)+'_T'])
        k = len(ts)
        require(ts.shape == (k,48,48), 'isometry shape')
        tails = integral(z[str(d)+'_tail_lines'])
        metric = integral(z[str(d)+'_tail_metric'])
        tails_valid(tails, metric, d-48, k)
        controls['repeated_tail_rejected_'+str(d)] = expect_failure(
            lambda: tails_valid(np.repeat(tails[:1], k, axis=0), metric, d-48, k))
        deleted = [set() for _ in range(k)]
        added = [[] for _ in range(k)]
        for entry in moves[str(d)]:
            require(isinstance(entry,list) and len(entry)==3, 'move format')
            j, indices, local_rows = entry
            require(type(j) is int and 0 <= j < k, 'image index')
            for i in indices:
                require(type(i) is int and 0 <= i < len(x) and i not in deleted[j], 'removal index')
                deleted[j].add(i)
            rows = integral(local_rows)
            require(rows.ndim == 2 and rows.shape[1] == 48, 'addition shape')
            added[j].extend(rows.tolist())
        owners = {}
        kept = [[] for _ in range(k)]
        duplicate_occurrences = 0
        for j,t in enumerate(ts):
            require(np.array_equal(t @ g @ t.T, g), 'nonisometry')
            # Integral coordinates plus norm six put every transformed head
            # in the inherited full minimum shell, rather than an assumed code.
            transformed = x @ t
            require(np.max(np.abs(transformed)) <= 32767, 'transform packing range')
            for i,key in enumerate(packed(transformed)):
                if i in deleted[j]:
                    continue
                if key in owners:
                    duplicate_occurrences += 1
                else:
                    owners[key] = j
                    kept[j].append(i)
        original_distinct = len(owners)
        added_pairs = 0
        new_count = 0
        for j in range(k):
            if not added[j]:
                continue
            a = integral(added[j])
            norm_six(a, g)
            cross = (a @ g) @ x[kept[j]].T
            require(np.all(cross <= 2), 'addition versus retained head violation')
            added_pairs += cross.size
            aa = cap_two(a, g)
            added_pairs += aa['pairs']
            for key in packed(a @ ts[j]):
                require(key not in owners, 'addition collision')
                owners[key] = j
                new_count += 1
        selected = len(owners)
        # Distinct additions are checked globally, including across images.
        # Retained/retained pairs inherit the complete class check above.
        # Cross-line pairs use lattice minimum six and global distinctness.
        result = 52416000 + selected + 2*k
        require(result > public, 'not a strict improvement')
        require(result == {51:52514772, 52:52613431, 53:52744738}[d], 'unexpected record count')
        output[str(d)] = {'public_comparator': public, 'selected_signed_heads': selected,
            'retained_distinct_heads': original_distinct, 'new_heads': new_count,
            'removed_occurrences': sum(map(len,deleted)), 'dedup_discarded_occurrences': duplicate_occurrences,
            'tail_lines': k, 'pure_points': 2*k, 'count': result, 'strict_gain': result-public,
            'addition_pair_checks': int(added_pairs), 'all_isometries_exact': True,
            'addition_global_collisions': 0}
    return {'status':'SCOPED_ACCEPT', 'created_utc': datetime.now(timezone.utc).isoformat(),
        'elapsed_seconds':time.monotonic()-started, 'witness_sha256':WITNESS_SHA,
        'gram_file_sha256':GRAM_FILE_SHA, 'edits_sha256':sha(moves_path),
        'verifier_sha256':sha(Path(__file__)), 'class':class_check, 'negative_controls':controls,
        'dimensions':output,
        'inherited_facts':['Archival Gram matrix is positive definite',
            'Its integral lattice has minimum squared norm six',
            'Its full norm-six shell has exactly 52416000 vectors'],
        'construction':'Remove every distinct selected signed shell head v; replace by (sqrt(3)/2*v, +/-sqrt(3)/2*t_j); add (0,+/-sqrt(3)*t_j). All points have squared norm six and pair products at most three.',
        'pair_coverage':{'shell_shell':'Inherited lattice minimum gives products <=3.',
            'shell_lift':'Selected heads removed; distinct shell heads have product <=3, so lifted product <=3*sqrt(3)/2<3.',
            'same_head_split':'Opposite tails give product (3/4)*(6-2)=3.',
            'same_line_distinct_heads':'Exact cap <=2; largest tail contribution 2 gives product <=(3/4)*(2+2)=3.',
            'different_lines':'All selected signed heads globally distinct, so head product <=3; absolute tail product <=1 gives <=(3/4)*(3+1)=3.',
            'pure_lift':'Product at most (3/2)*2=3.',
            'pure_pure':'Different lines have absolute product <=1, giving <=3; antipodes give -6.',
            'pure_shell':'Orthogonal subspaces give zero.'},
        'limitations':['No verification of inherited full shell cardinality or minimum from scratch.',
            'Public comparison is dated 27 December 2026; no absolute priority claim.',
            'Only dimensions 51, 52 and 53 are in scope; no new 49D/50D result is asserted.']}

if __name__ == '__main__':
    try:
        receipt = run()
    except Exception as exc:
        receipt = {'status':'REJECT_OR_ERROR', 'reason':repr(exc)}
        print(json.dumps(receipt,indent=2))
        raise
    print(json.dumps(receipt,indent=2))
