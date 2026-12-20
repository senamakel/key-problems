import sys

import numpy as np
from tov import *

G, c1, dr, c2 = map(float, sys.argv[1:5])
et = G / c1
eos = PW([(0.0, 0.0, 1.0), (1.0, et * (1 + dr), c2)], poly=(G, et, 1.0))
pcs = np.concatenate([np.logspace(-2, 0, 20, endpoint=False), np.logspace(0, 4, 60)]) * (1 + 1e-9)
for pc in pcs:
    try:
        R, M = star(eos, pc)
        print("%10.4g %9.5f %9.5f %8.5f" % (pc, M, R, M / R))
    except Exception:
        print(pc, "fail")
