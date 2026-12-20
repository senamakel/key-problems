import itertools
from multiprocessing import Pool

import numpy as np
from tov import *


def analyse(args, n=160, rtol=1e-10):
    G, c1, dr, c2 = args  # p_t=1; cs2 at transition c1=G/et ; jump dr*eps_t
    et = G / c1
    eos = PW([(0.0, 0.0, 1.0), (1.0, et * (1 + dr), c2)], poly=(G, et, 1.0))
    pcs = np.concatenate(
        [np.logspace(-2.5, 0, n // 2, endpoint=False), np.logspace(0, 2.0, n // 2)]
    )  # below and above transition
    # skip pc exactly at 1
    pcs = pcs * (1 + 1e-9)
    s = []
    for pc in pcs:
        try:
            R, M = star(eos, pc, rtol=rtol)
            s.append((pc, M, R, M / R))
        except Exception:
            s.append((pc, np.nan, np.nan, np.nan))
    s = np.array(s)
    M = s[:, 1]
    dM = np.diff(M)
    stable = np.zeros(len(M), bool)
    stable[:-1] = dM > 0
    stable[-1] = False
    # stable = dM/dpc>0 ; mark node stable if forward diff >0 (approx)
    ok = stable & np.isfinite(M)
    ig = np.nanargmax(M)
    Cg = s[ig, 3]
    # stable C max
    if ok.any():
        j = np.where(ok)[0][np.nanargmax(s[ok, 3])]
    else:
        j = ig
    return args, Cg, s[ig, 1], s[j, 3], s[j, 1], s[j, 2], pcs[ig], pcs[j]


if __name__ == "__main__":
    grid = list(
        itertools.product(
            [2.0, 3.0], [0.1, 0.2, 0.3, 0.5, 0.7, 1.0], [0.5, 1, 2, 4, 8], [0.3, 0.6, 1.0]
        )
    )
    with Pool(8) as P:
        res = P.map(analyse, grid)
    res.sort(key=lambda r: -(r[3] - r[1]))
    for r in res[:15]:
        print(r)
    print(len(res), "best excess", res[0][3] - res[0][1])
