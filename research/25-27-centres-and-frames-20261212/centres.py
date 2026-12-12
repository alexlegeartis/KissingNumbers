"""Verify the 25D exchange and an independent range of motion for each new point."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "verifications/improved/dim25-critical-cluster/source"))
import verify_general as exact

SOURCE = "9c1e833046d06eba996cbe785f8490c16d2175374db7dbce8eba628e5c922ceb"
RESTORED = (0, 2, 0, 0, 2, -2, 0, 2, 0, 0, -2, -2, 0, 0, 0, 0, 0, 0, 0, 2, 0, -2, 0, 0)


def margin_check(lo, hi, bulk, label, circle):
    """Integer upper enclosures with a margin of 1/2500 on all nonautomatic pairs."""
    scale = exact.SCALE
    limit = 16 * scale - scale // 2500
    assert scale % 2500 == 0
    assert np.all(hi >= lo) and int((hi - lo).max()) <= 2
    assert np.max(np.abs(lo)) <= 566_000_000
    # If L differs from the scaled point by at most 2 per entry, the
    # quadratic correction is at most 25*(4*max|L| + 4).
    correction = 25 * (4 * 566_000_000 + 4)
    assert 25 * 566_000_000**2 + correction < 2**63
    n = len(label)
    automatic = ((label[:, None] == label) & (circle[:, None] != circle))
    for start in range(0, len(lo), 128):
        stop = min(start + 128, len(lo))
        gram = lo[start:stop] @ lo.T
        test = np.arange(start, stop)[:, None] < np.arange(len(lo))
        if start < n:
            test[:n-start, :n] &= ~automatic[start:stop]
        assert int(gram[test].max(initial=0)) + correction <= limit * scale
    dot, bound = exact.checked_mm(lo[n:, :24], bulk.T)
    err = 2 * int(np.abs(bulk).sum(1).max())
    assert bound + err < 2**63 and int(dot.max()) + err <= limit
    # A simultaneous chord displacement of 1/32768 on the radius sqrt(32)
    # sphere changes a product by at most 2*sqrt(32)/32768.
    assert 4 * 32 * 2500**2 < 32768**2


def check(source=None):
    raw = (HERE / "data/centres25.json").read_bytes()
    cert = json.loads(raw)
    shell, _ = exact.independent_shell()
    co, den, removed, label, circle, centres, groups = exact.reconstruct(cert, set(shell))
    assert len(removed) == 2001 and len(co) == 3036 and len(label) == 2913
    assert len(shell) - len(removed) + len(co) == cert["points"] == 197595
    for a, d in zip(co, den):
        assert exact.field_dot(a, a) == [32*d*d, 0, 0, 0]
    for k in range(len(cert["classes"])):
        # Stored centres are doubled. Distinct centres in a class have
        # product at most 4. Their orthogonal radius vectors contribute <=12.
        c = centres[groups == k]
        gram, _ = exact.checked_mm(c, c.T)
        assert np.triu(gram, 1).max() <= 16
    bulk = np.array([x for x in shell if x not in removed], np.int64)
    lo, hi = map(np.array, zip(*(exact.enclosure(a, d) for a, d in zip(co, den))))
    margin_check(lo, hi, bulk, label, circle)

    # Strictly interior circle feet make it enough to count common
    # neighbours of the two endpoints. The doubled-centre products are
    # small integers, accumulated exactly in binary32.
    assert all(any(a[:, 24]) for a in co[:len(label)])
    assert np.abs(centres).max() <= 8 and np.abs(bulk).max() <= 4
    exposed = sum(int(((block.astype("f") @ centres.T.astype("f")).max(1) < 32).sum())
                  for block in np.array_split(bulk, 100))

    owners = list(map(tuple, cert["local_owners"]))
    assert len(owners) == 59 and RESTORED not in removed and owners[-1] in removed
    previous = owners[:-1] + [RESTORED]
    if source is not None:
        old = source.read_bytes()
        assert sha256(old).hexdigest() == SOURCE
        prior = json.loads(old)
        assert prior["classes"] == cert["classes"] and not prior["new_owners"]
        assert prior["points"] == 197595 and prior["local_owners"][32] == list(RESTORED)
        assert sorted(map(tuple, prior["local_owners"])) == sorted(previous)
    # The retained shell is intrinsic. Every other hyperplane misses at
    # least 262080 / 32 = 8190 shell points by the second moment.
    shell = np.asarray(shell, np.int64)
    assert np.array_equal(shell.T @ shell, 262080 * np.eye(24, dtype=np.int64))
    assert len(shell) - 262080 // 32 + len(co) < len(bulk)
    new_sum = bulk.sum(0)
    old_sum = new_sum - RESTORED + np.array(owners[-1])
    assert (old_sum @ old_sum, new_sum @ new_sum) == (95664, 95696)
    return dict(points=cert["points"], sha256=sha256(raw).hexdigest(),
                retained=len(bulk), circles=len(centres), rational_points=len(co)-len(label),
                squared_sum_before=int(old_sum @ old_sum), squared_sum_after=int(new_sum @ new_sum),
                independent_chord_radius="1/32768", free_parameters=len(label)+24*(len(co)-len(label)),
                shell_points_without_circle_contacts=exposed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Compare against Takhanov's pinned exact.json")
    if not __debug__:
        parser.error("Use Python without -O")
    print(json.dumps(check(parser.parse_args().source), indent=2))
