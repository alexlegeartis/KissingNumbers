"""Lower bounds on inequivalent codes using functions of their inner-product counts."""
from pathlib import Path
import sys
import numpy as np
from four_states import prepare


def count(dim):
    fixed, num, den, states = prepare(dim, Path(__file__).parent)
    n = len(states)
    digits = np.arange(4**n)[:,None] // 4**np.arange(n) % 4
    # The statistic is a linear combination of counts of floored inner
    # products over unordered pairs. Dropping common fixed-fixed contributions
    # only adds a constant. Equal statistics alone do not imply congruence.
    rng = np.random.default_rng(20261203)
    weights = rng.integers(1,10**9,257,dtype=np.int64)
    def statistic(gram):
        return np.bincount(gram.ravel()+128, minlength=257) @ weights
    total = np.zeros(len(digits),dtype=np.int64)
    unpaired_stat = total.copy()
    unpaired_count = total.copy()
    # In 26D all rational rows lack antipodes. The integral fixed set is antipodal.
    assert len(den) in (0,104)
    for i, group in enumerate(states):
        local = []
        raw_local = []
        for v in group:
            vv = v.astype(np.int32)
            internal = statistic((vv @ vv.T)[np.triu_indices(len(v),1)])
            rational = statistic((np.asarray(vv.astype(object) @ num.T.astype(object) // den.astype(object),dtype=int)))
            val = internal + rational
            for k in range(0,len(fixed),4096):
                dots = vv.astype(np.float32) @ fixed[k:k+4096].astype(np.float32).T
                val += statistic(dots.astype(np.int32))
            local.append(val)
            raw_local.append(internal+rational)
        ii = digits[:,i]
        total += np.asarray(local)[ii]
        unpaired_stat += np.where(ii >= 2, np.asarray(raw_local)[ii], 0)
        unpaired_count += (ii>=2)*len(group[0])
        for j in range(i):
            jj=digits[:,j]
            pair = np.array([[statistic(v.astype(np.int32) @ t.T) for t in states[j]] for v in group])
            total += pair[ii,jj]
            unpaired_stat += np.where((ii>=2)&(jj>=2),pair[ii,jj],0)
    invariants = np.stack([total,unpaired_stat,unpaired_count],axis=1)
    antipodal_switches = np.all(digits<2,axis=1)
    return len(np.unique(invariants,axis=0)),len(np.unique(invariants[antipodal_switches],axis=0))


if __name__ == "__main__":
    for d in map(int,sys.argv[1:] or [26,27]):
        all_count, paired_count = count(d)
        print(f"{d}D: {all_count} inequivalent configurations certified, including {paired_count} with every switch paired",flush=True)
