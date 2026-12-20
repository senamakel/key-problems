from scan_rand import *


def full(seed, jumps):
    rng = np.random.default_rng(seed)
    eos, par = make(rng, jumps)
    pcs = np.logspace(-2.5, 6, 260) * (1 + 1e-7)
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
    return seed, jumps, ig, j, pcs[ig], pcs[j], M[ig], M[j], C[ig], C[j], eos.segs


if __name__ == "__main__":
    tasks = []
    for jumps in [False, True]:
        with Pool(48) as P:
            res = P.starmap(run, [(s, jumps) for s in range(1500)])
        tasks += [(s, jumps) for s, r in res if r and r["Cmaxstable"] > r["Ctov"] * (1 + 1e-6)]
    with Pool(48) as P:
        out = P.starmap(full, tasks)
    gen = [o for o in out if o[3] != o[2] and o[9] > o[8] * (1 + 1e-6)]
    print("candidates", len(out), "real violations after wider range", len(gen))
    gen.sort(key=lambda o: -(o[9] - o[8]))
    for o in gen[:6]:
        print(o[:10])
        print("   ", [tuple(round(float(x), 4) for x in s) for s in o[10]])
    print(
        "jumps=False real:",
        sum(1 for o in gen if not o[1]),
        "jumps=True real:",
        sum(1 for o in gen if o[1]),
    )
