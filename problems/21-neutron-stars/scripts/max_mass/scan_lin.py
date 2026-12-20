import itertools
from multiprocessing import Pool

import numpy as np
from tov import *


def build(c1, pt, J, c2, e0=1.0):
    et = e0 + pt / c1
    return PW([(0.0, e0, c1), (pt, et + J, c2)])


def analyse(a, n=70):
    c1, pt, J, c2 = a
    eos = build(*a)
    pcs = np.concatenate(
        [np.logspace(-3, 0, n // 2, endpoint=False) * pt, np.logspace(0, 3, n) * pt]
    ) * (1 + 1e-9)
    s = []
    for pc in pcs:
        try:
            R, M = star(eos, pc, rtol=1e-9)
            s.append((M, R))
        except Exception:
            s.append((np.nan, np.nan))
    s = np.array(s)
    M = s[:, 0]
    C = M / s[:, 1]
    good = np.isfinite(M)
    ig = np.nanargmax(M)
    d = np.diff(M)
    st = np.r_[d > 0, False] & good
    # third family: stable nodes with pc>pt
    third = st & (pcs > pt * 1.0000001)
    Ct = C[third].max() if third.any() else np.nan
    return (
        a,
        C[ig],
        M[ig],
        pcs[ig] / pt,
        Ct,
        (M[third][np.nanargmax(C[third])] if third.any() else np.nan),
    )


if __name__ == "__main__":
    grid = list(
        itertools.product(
            [0.2, 1 / 3, 0.5, 1.0], [0.05, 0.1, 0.2, 0.4, 0.8], [0.5, 1, 2, 4], [0.5, 1.0]
        )
    )
    with Pool(32) as P:
        res = P.map(analyse, grid)
    ok = [r for r in res if np.isfinite(r[4])]
    ok.sort(key=lambda r: -(r[4] - r[1]))
    print(len(res), len(ok))
    for r in ok[:12]:
        print(r)
    print(
        "twin-like (global max on hadronic branch):",
        sum(1 for r in ok if r[3] <= 1.0001 and r[4] > r[1]),
    )
