"""Numerical exploration of the maximally compact star p = e - e0. NOT a proof.

Units: e0 = 1 and G = c = 1, with lengths and masses scaled by sqrt(4 pi) so that pi drops out:
  dy/dx = x^2 (p + 1),   dp/dx = -(2p + 1)(y + x^3 p) / (x (x - 2y)),
where x = sqrt(4 pi e0) r and y = sqrt(4 pi e0) m. The star starts at x = 0 with central pressure
P, and its surface is where p = 0. Compactness is C = y / x at the surface.
Run: uv run --group explore python scripts/causal_star.py
"""

from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar


def star(pc: float, x0: float = 1e-4) -> tuple[float, float, float]:
    """Return (compactness, mass y, radius x) of the star with central pressure pc."""

    def rates(x, s):
        y, p = s
        return [x * x * (p + 1), -(2 * p + 1) * (y + x**3 * p) / (x * (x - 2 * y))]

    def surface(x, s):
        return s[1]

    surface.terminal, surface.direction = True, -1
    r = solve_ivp(
        rates,
        [x0, 50],
        [x0**3 * (pc + 1) / 3, pc],
        events=surface,
        rtol=1e-12,
        atol=1e-14,
        method="DOP853",
    )
    x, (y, _) = r.t_events[0][0], r.y_events[0][0]
    return y / x, y, x


if __name__ == "__main__":
    for pc in (0.5, 1, 2, 2.029, 3, 5.2, 10, 30):
        print(pc, star(pc))
    best = minimize_scalar(
        lambda p: -star(p)[1], bounds=(0.5, 10), method="bounded", options={"xatol": 1e-10}
    )
    print("maximum mass at P =", best.x, "mass", -best.fun, "C there", star(best.x)[0])
    top = minimize_scalar(
        lambda p: -star(p)[0], bounds=(1, 10), method="bounded", options={"xatol": 1e-10}
    )
    print("compactness keeps rising past it, to", -top.fun, "at P =", top.x, "(unstable stars)")


def star_with_jump(pc: float, p_jump: float = 0.2, jump: float = 4.0, x0: float = 1e-4):
    """The star of the equation of state e = 1 + p below p_jump and 1 + jump + p above it.

    Returns (compactness, mass y, radius x), in the units of `star`. For pc <= p_jump there is
    no core, and it is the star of `star`.
    """
    if pc <= p_jump:
        return star(pc, x0)
    k = 1.0 + jump

    def core(x, s):
        y, p = s
        return [x * x * (p + k), -(2 * p + k) * (y + x**3 * p) / (x * (x - 2 * y))]

    def crust(x, s):
        y, p = s
        return [x * x * (p + 1), -(2 * p + 1) * (y + x**3 * p) / (x * (x - 2 * y))]

    def ends(x, s):
        return s[1] - p_jump

    ends.terminal, ends.direction = True, -1
    r = solve_ivp(
        core,
        [x0, 50],
        [x0**3 * (pc + k) / 3, pc],
        events=ends,
        rtol=1e-12,
        atol=1e-14,
        method="DOP853",
    )
    xj, (yj, _) = r.t_events[0][0], r.y_events[0][0]

    def surface(x, s):
        return s[1]

    surface.terminal, surface.direction = True, -1
    r = solve_ivp(
        crust, [xj, 50], [yj, p_jump], events=surface, rtol=1e-12, atol=1e-14, method="DOP853"
    )
    x, (y, _) = r.t_events[0][0], r.y_events[0][0]
    return y / x, y, x
