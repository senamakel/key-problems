import itertools
from multiprocessing import Pool

import numpy as np
from tov import *


def seqs(a):
    pt, p2, cm = a
    e2 = 1 + pt + (p2 - pt) / cm
    eos = PW([(0.0, 1.0, 1.0), (pt, 1 + pt, cm), (p2, e2, 1.0)])
    pcs = np.logspace(-2, 4, 150) * pt
    M = []
    R = []
    for pc in pcs:
        try:
            r, m = star(eos, pc, rtol=1e-10)
            M.append(m)
            R.append(r)
        except Exception:
            M.append(np.nan)
            R.append(np.nan)
    M = np.array(M)
    R = np.array(R)
    C = M / R
    ok = np.isfinite(M)
    ig = np.nanargmax(M)
    st = np.r_[np.diff(M) > 0, False] & ok
    st[ig] = True
    Cs = np.where(st, C, -1)
    j = Cs.argmax()
    return a, ig, j, pcs[ig] / pt, pcs[j] / pt, M[ig], M[j], C[ig], C[j]


if __name__ == "__main__":
    grid = list(
        itertools.product([0.1, 0.2, 0.3], [0.4, 0.6, 1.0, 2.0, 4.0], [0.01, 0.02, 0.05, 0.1])
    )
    with Pool(48) as P:
        r = P.map(seqs, grid)
    r = [x for x in r if x[2] != x[1] and x[8] > x[7] * (1 + 1e-6) and x[6] < x[5]]
    r.sort(key=lambda x: -(x[8] - x[7]))
    print(len(r))
    [print(x) for x in r[:8]]
