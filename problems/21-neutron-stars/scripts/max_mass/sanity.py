import math

from scipy.optimize import minimize_scalar
from tov import *

eos = PW([(0.0, 1.0, 1.0)])
f = lambda lp: -(star(eos, math.exp(lp))[0] ** 0) * star(eos, math.exp(lp))[1]
r = minimize_scalar(f, bracket=(0, 0.7, 1.5), tol=1e-10)
pc = math.exp(r.x)
R, M = star(eos, pc)
print("p=eps-e0 TOV: pc", pc, "M", M, "R", R, "C", M / R, "(expect 0.3543; M=0.0851/sqrt(e0)? )")
eos = PW([(0.0, 1.0, 1e12)])
for pc in [0.001, 0.01, 0.1, 1.0]:
    R, M = star(eos, pc)
    C = M / R
    print(
        pc,
        "C",
        C,
        "pc/eps num",
        pc,
        "Schw",
        (1 - math.sqrt(1 - 2 * C)) / (3 * math.sqrt(1 - 2 * C) - 1) if C < 4 / 9 else None,
    )
