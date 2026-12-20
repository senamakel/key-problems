import numpy as np
from scipy.integrate import solve_ivp


# EOS: list of segments in p; each: (p_lo, eps_lo, cs2) linear eps(p)=eps_lo+(p-p_lo)/cs2 ; jumps encoded by eps_lo > previous end.
class PW:
    def __init__(s, segs, poly=None):
        s.segs = segs
        s.pb = np.array([x[0] for x in segs])
        s.poly = poly  # poly=(Gamma,eps_t,p_t): eps=eps_t*(p/p_t)^(1/Gamma) below segs[1][0]

    def eps(s, p):
        if s.poly is not None and p < s.segs[1][0]:
            G, et, pt = s.poly
            return et * (p / pt) ** (1 / G)
        i = max(np.searchsorted(s.pb, p, side="right") - 1, 0)
        p0, e0, c = s.segs[i]
        return e0 + (p - p0) / c


def star(eos, pc, rtol=1e-12, method="DOP853", atolf=1e-12):
    ec = eos.eps(pc)
    r0 = 1e-9 * (1 / (ec)) ** 0.5
    m0 = 4 / 3 * np.pi * ec * r0**3

    def f(r, y):
        p, m = y
        if p <= 0:
            return [0, 0]
        e = eos.eps(p)
        return [-(e + p) * (m + 4 * np.pi * r**3 * p) / (r * (r - 2 * m)), 4 * np.pi * r * r * e]

    # split at transition pressures (jumps) so ODE is smooth within segments
    y = [pc, m0]
    r = r0
    bps = sorted([b for b in eos.pb if 0 < b < pc], reverse=True)
    for b in bps + [0.0]:
        ev = lambda r, y, b=b: y[0] - b
        ev.terminal = True
        ev.direction = -1
        sol = solve_ivp(
            f, [r, 1e3], y, events=ev, rtol=rtol, atol=[atolf * pc * 1e-3, 1e-30], method=method
        )
        r = sol.t_events[0][0]
        y = sol.y_events[0][0].copy()
        y[0] = b
        # step just below b: eos.eps uses side='right' so p=b uses upper segment; nudge
        if b > 0:
            y[0] = b * (1 - 1e-15)
    return r, y[1]


def seq(eos, pcs, **k):
    out = []
    for pc in pcs:
        R, M = star(eos, pc, **k)
        out.append((pc, M, R, M / R))
    return np.array(out)


def star2(eos, pc, rtol=1e-12, method="DOP853", d0=1e-10):
    """Independent method: pressure as the independent variable, no event location; surface is the end point p=0."""
    e = eos.eps(pc)
    p1 = pc * (1 - d0)
    r = np.sqrt(3 * (pc - p1) / (2 * np.pi * (e + pc) * (e + 3 * pc)))
    m = 4 / 3 * np.pi * e * r**3

    def f(p, y):
        r, m = y
        e = eos.eps(p)
        dr = -r * (r - 2 * m) / ((e + p) * (m + 4 * np.pi * r**3 * p))
        return [dr, 4 * np.pi * r * r * e * dr]

    bps = sorted([b for b in eos.pb if 0 < b < p1], reverse=True)
    top = p1
    y = [r, m]
    for b in bps + [0.0]:
        lo = b * (1 + 1e-14) if b > 0 else 0.0
        # integrate in p from top down to b (segment above b uses upper EOS since eps(p) side='right')
        pend = max(b, 0.0)
        sol = solve_ivp(f, [top, pend], y, rtol=rtol, atol=[1e-30, 1e-30], method=method)
        y = sol.y[:, -1]
        top = pend if b == 0 else b * (1 - 1e-15)
    return y[0], y[1]
