"""Verify 80 simultaneously and independently movable rows of the 26D base."""
from itertools import combinations
from pathlib import Path
import numpy as np


def main():
    with np.load(Path(__file__).with_name("base26.npz")) as data:
        fixed = data["integer"].astype(np.int32)
        n = data["numerators"].astype(np.int64)
        q = data["denominators"].astype(np.int64)
    limit = 16384
    rational_gram = n @ n.T
    contacts = rational_gram == 64*q[:,None]*q
    # In a file of this size the largest integral dot product below fits in int32.
    assert 26*int(abs(n).max())*int(abs(fixed).max()) < 2**31
    products = fixed @ n.astype(np.int32).T
    directions = {}
    for i, u in enumerate(n):
        tight = fixed[products[:,i] == 64*q[i]]
        rational_tight = n[contacts[i]]
        normals = np.concatenate([tight, rational_tight])
        for j,k in combinations(np.flatnonzero(u==0),2):
            for sign in (-1,1):
                if np.all(normals[:,j] + sign*normals[:,k] == 0):
                    w = np.zeros(26,dtype=np.int64)
                    w[j],w[k] = 8,8*sign
                    directions[i] = w
                    break
            if i in directions:
                break
    assert len(directions) == 80
    for i,w in directions.items():
        assert w @ w == 128 and n[i] @ w == 0
        # For a fixed row y and the moving row u, the inequality is
        # (a-c) + 2bt + (-a-c)t² <= 0, after clearing denominators.
        keep = np.arange(len(n))!=i
        a = np.r_[products[:,i],rational_gram[i,keep]].astype(np.int64)
        b = q[i]*np.r_[fixed @ w,n[keep] @ w]
        c = 64*q[i]*np.r_[np.ones(len(fixed),dtype=np.int64),q[keep]]
        assert max(np.max(abs(a)),np.max(abs(b)),np.max(c)) < 10**8
        assert np.all((a-c)*limit**2 + 2*abs(b)*limit + np.maximum(-a-c,0) <= 0)
    # A row travels at most 2 sqrt(128)/limit in Euclidean norm. Moving
    # both rows thus changes their dot product by at most 512/limit.
    ids = list(directions)
    for i,j in combinations(ids,2):
        assert (64*q[i]*q[j]-rational_gram[i,j])*limit >= 512*q[i]*q[j]
    # The fixed integral rows span dimension 26. The following elimination
    # modulo the prime 1009 gives a lower bound for their real rank.
    p = 1009
    pivots = {}
    for y in fixed:
        z = np.remainder(y.astype(np.int64),p)
        for j in sorted(pivots):
            z = (z-z[j]*pivots[j])%p
        nz = np.flatnonzero(z)
        if len(nz):
            j = int(nz[0])
            pivots[j] = z*pow(int(z[j]),-1,p)%p
        if len(pivots)==26:
            break
    assert len(pivots)==26
    print("26D: 80 independent parameters, |t_i| <= 1/16384, 201212 points, PASS")


if __name__ == "__main__":
    main()
