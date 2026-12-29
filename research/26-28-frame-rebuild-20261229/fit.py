"""Reoptimize the 190 long rows after choosing another first-block frame family."""
import os
for var in ['OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ[var] = '1'
import numpy as np
from scipy.optimize import minimize
import argparse
import multiprocessing as mp
from assemble import HERE, layers, selected, changed
from verify import long_rows

RADIUS = np.sqrt(128)


def near(R, A):
    ii, jj = [], []
    for j in range(0, len(A), 4096):
        p, q = np.where(R @ A[j:j+4096].T > 60)
        ii.append(p)
        jj.append(q + j)
    return np.concatenate(ii), np.concatenate(jj)


def fit(i):
    _, parts, _ = selected(26, [i])
    extra = changed(26, parts)
    u, v = near(start, extra.astype(float))
    who = np.r_[rows, u]
    guards = np.vstack([base[cols], extra[v]]).astype(float)
    target = 64 - .000002

    def objective(t):
        t = t.reshape(-1, 26)
        norm = np.linalg.norm(t, axis=1)[:, None] / RADIUS
        x = t / norm
        a = np.maximum(0, x @ x.T - target)
        np.fill_diagonal(a, 0)
        b = np.einsum('ij,ij->i', x[who], guards) - target
        active = np.flatnonzero(b > 0)
        b = b[active]
        loss = .25 * (a.ravel() @ a.ravel()) + .5 * (b @ b)
        grad = a @ x
        np.add.at(grad, who[active], guards[active] * b[:, None])
        grad = (grad - x * (grad * x).sum(1)[:, None] / 128) / norm
        return loss, grad.ravel()

    res = minimize(objective, start.ravel(), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=900, ftol=1.e-25, gtol=1.e-12, maxcor=14))
    y = res.x.reshape(-1, 26)
    y = y * (RADIUS / np.linalg.norm(y, axis=1)[:, None])
    r = np.rint(y * 2**26).astype(np.int32)
    long_rows(np.vstack([base, extra]), r)
    return r


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads', type=int, default=4)
    args = parser.parse_args()
    base, _, _, _ = layers(26)
    start = np.load(HERE / 'seed.npy').astype(float)
    start *= RADIUS / np.linalg.norm(start, axis=1)[:, None]
    rows, cols = near(start, base)
    with mp.get_context('fork').Pool(args.threads) as pool:
        variants = np.stack(pool.map(fit, range(64)))
    np.save('fitted.npy', variants)
    print(len(variants), 'sets of long rows verified')
