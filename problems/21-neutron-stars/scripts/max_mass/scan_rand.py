from multiprocessing import Pool

import numpy as np
from tov import *


def make(rng, jumps):
    k = rng.integers(2, 6)  # segments
    pb = np.sort(np.exp(rng.uniform(np.log(0.02), np.log(3), k - 1)))
    cs = np.where(rng.random(k) < 0.3, 1.0, np.exp(rng.uniform(np.log(0.03), 0, k)))
    segs = []
    e = 1.0
    p = 0.0
    for i in range(k):
        if i > 0:
            e += (pb[i - 1] - p) / cs[i - 1]
            p = pb[i - 1]
            if jumps and rng.random() < 0.5:
                e += np.exp(rng.uniform(np.log(0.05), np.log(10))) * e
        segs.append((p, e, cs[i]))
    return PW(segs), (pb, cs)


def run(seed, jumps):
    rng = np.random.default_rng(seed)
    eos, par = make(rng, jumps)
    pcs = np.logspace(-2.5, 2.5, 110) * (1 + 1e-7)
    M = []
    R = []
    for pc in pcs:
        try:
            r, m = star(eos, pc, rtol=1e-9)
            M.append(m)
            R.append(r)
        except Exception:
            M.append(np.nan)
            R.append(np.nan)
    M = np.array(M)
    R = np.array(R)
    C = M / R
    ok = np.isfinite(M)
    if ok.sum() < 20:
        return seed, None
    ig = np.nanargmax(M)
    if ig >= len(M) - 2:
        return seed, None  # no max within range
    st = np.r_[np.diff(M) > 0, False] & ok
    st[ig:] = st[ig:] & False if False else st[ig:]
    # stable set: nodes with dM>0 ; includes TOV node index ig itself (dM>0 forward false) -> add
    st[ig] = True
    Cs = np.where(st, C, -1)
    j = Cs.argmax()
    # also first-branch only: nodes up to first max
    d = np.diff(M)
    first = np.where(d < 0)[0]
    f0 = first[0] if len(first) else ig
    Cfirst = np.nanmax(C[: f0 + 1])
    return seed, dict(
        Ctov=C[ig],
        Cmaxstable=Cs[j],
        j=j,
        ig=ig,
        Cfirst=Cfirst,
        Cfirst_at_end=C[f0],
        tw=(j > ig) or (st[ig + 1 :].any() and True),
    )


if __name__ == "__main__":
    for jumps in [False, True]:
        with Pool(48) as P:
            res = P.starmap(run, [(s, jumps) for s in range(1500)])
        res = [(s, r) for s, r in res if r]
        viol = [(s, r) for s, r in res if r["Cmaxstable"] > r["Ctov"] * (1 + 1e-6)]
        # first-branch-only violation: max C on the first rising segment exceeds C at its end (first local max of M)
        v1 = [(s, r) for s, r in res if r["Cfirst"] > r["Cfirst_at_end"] * (1 + 1e-6)]
        print(
            "jumps",
            jumps,
            "valid",
            len(res),
            "viol(all stable)",
            len(viol),
            "viol(first branch)",
            len(v1),
        )
        viol.sort(key=lambda x: -(x[1]["Cmaxstable"] - x[1]["Ctov"]))
        for s, r in viol[:3]:
            print(s, r)
        v1.sort(key=lambda x: -(x[1]["Cfirst"] - x[1]["Cfirst_at_end"]))
        for s, r in v1[:3]:
            print("first", s, r)
