import numpy as np
from scipy.optimize import minimize_scalar
from tov import *


def eosAD(pt, D, a=1.0):
    return PW([(0.0, a, 1.0), (pt, a + pt + D, 1.0)])  # eps=a+p below pt ; a+D+p above


def twin(pt, D, rtol=1e-12, method="DOP853", n=120):
    eos = eosAD(pt, D)
    kw = dict(rtol=rtol, method=method)
    # hadronic branch max: M increasing? find max on (0,pt]
    pcH = np.linspace(pt * 0.02, pt * (1 - 1e-9), 40)
    MH = np.array([star(eos, p, **kw)[1] for p in pcH])
    ih = MH.argmax()
    if ih < len(MH) - 1:
        return None  # hadronic max interior (would need refinement)
    RH = star(eos, pcH[-1], **kw)
    MH, RH = RH[1], RH[0]
    pcs = pt * np.logspace(0.0001, 4, n)
    s = []
    for p in pcs:
        try:
            R, M = star(eos, p, **kw)
            s.append((M, R))
        except Exception:
            s.append((np.nan, np.nan))
    s = np.array(s)
    M = s[:, 0]
    d = np.diff(M)
    # third branch: first local max of M for pc>pt after a local min
    mins = [i for i in range(1, len(M) - 1) if d[i - 1] < 0 and d[i] > 0]
    if not mins:
        return None
    i0 = mins[0]
    maxs = [i for i in range(i0 + 1, len(M) - 1) if d[i - 1] > 0 and d[i] < 0]
    if not maxs:
        return None
    i1 = maxs[0]
    f = lambda lp: -star(eos, np.exp(lp), **kw)[1]
    r = minimize_scalar(
        f, bracket=(np.log(pcs[i1 - 1]), np.log(pcs[i1]), np.log(pcs[i1 + 1])), tol=1e-10
    )
    pc3 = np.exp(r.x)
    R3, M3 = star(eos, pc3, **kw)
    return dict(
        pt=pt,
        D=D,
        MH=MH,
        RH=RH,
        CH=MH / RH,
        pc3=pc3 / pt,
        M3=M3,
        R3=R3,
        C3=M3 / R3,
        pcmin=pcs[i0] / pt,
        twin=M3 < MH,
        margin=M3 / R3 - MH / RH,
    )


if __name__ == "__main__":

    best = []
    for pt in [0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0]:
        for D in [1, 2, 3, 4, 6, 8, 12, 20]:
            r = twin(pt, D, rtol=1e-9, n=80)
            if r and r["twin"]:
                best.append(r)
                print(
                    {
                        k: (round(float(v), 5) if not isinstance(v, (bool, np.bool_)) else bool(v))
                        for k, v in r.items()
                    }
                )
