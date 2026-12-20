"""The maximally compact causal star: its compactness, certified. Ginzburg, Key Problems, section 21.

Compactness is C = G M / (R c^2). Causality (sound no faster than light) is what keeps C below
Buchdahl's 4/9. The matter that lets a star be most compact has p = e - e0 (sound speed exactly
c, and zero pressure at the surface, where the density is e0). Its stars are one family, with
the central pressure as the one parameter. Their compactness is quoted as 0.3543 or 0.354 or
R_min = 2.83 G M / c^2 (Koranda, Stergioulas and Friedman 1997, ApJ 488, 799; Lattimer and
Prakash 2007, Phys. Rep. 442, 109, arXiv:astro-ph/0612440; Haensel and Zdunik 1989). Those
come from integrating the Tolman-Oppenheimer-Volkoff equations with floats. Here they are proved.

Units: G = c = 1 and e0 = 1. Scale radius and mass by sqrt(4 pi e0): x = sqrt(4 pi e0) r and
y = sqrt(4 pi e0) m. Then pi is gone, and the equations are

    dy/dx = x^2 (p + 1),       dp/dx = -(2p + 1)(y + x^3 p) / (x (x - 2y)),

and C = y / x. The program calls x and y `r` and `m`; C is unchanged by the scale. The centre,
x = 0, is a singular point of these equations. The star is followed from x0 = 1/100, from a
series at the centre with an error that is bounded on paper and checked here (see
`the_series_errors_are_bounded`). That bound is the one thing `totum --evidence` lists as
assumed about the start of each star.

What is proved (all over the central pressures that are listed, in units of e0):

* `the_most_compact_star_is_above_0_35404`: at central pressure 2.0290 to 2.0292, the mass is
  0.30177094184 to 0.30177094192 and the compactness is 0.35404 to 0.35405. (Floats: the
  maximum mass is at 2.029097, with C = 0.3540425.)
* `no_central_pressure_between_0_05_and_40_is_heavier`: outside 2.0286 to 2.0296, every star with
  central pressure from 0.05 to 40 has a mass below 0.30177094184, which is below the mass of
  the star above. So the heaviest star in that range has its central pressure in 2.0286 to
  2.0296, and `the_star_just_below_it_is_as_compact` and `the_star_just_above_it_is_as_compact`
  give C of 0.35403 to 0.35405 for those pressures. The compactness of the heaviest star is
  0.35404, not 0.3543.

What is not proved: the stars of central pressure below 0.05 and above 40 (the mass there is
known to be smaller by floats, not by proof), that the mass has no other maximum between the
boxes that is within 1e-10 of it (what is shown is that no star in the range is heavier than
the bounds say), and the stability of a star by a derivative of its mass. A box is shown as a
whole: the enclosures are of every star in it at once.
"""

# One star is followed outwards from a small radius x0 = 1/100, with the pressure and the mass
# there taken from the series below (see `_start_errors`). `_pc`, `_ep` and `_em` never change:
# they are the central pressure and the two errors of the series.
_r = unknown("r", role="state", description="radius, scaled by sqrt(4 pi e0)")
_m = unknown("m", role="state", description="mass inside r, scaled by sqrt(4 pi e0)")
_p = unknown("p", role="state", description="pressure at r, in units of e0")
_pc = unknown("pc", role="parameter", description="central pressure, in units of e0")
_ep = unknown("ep", role="parameter", description="error of the series for p at x0")
_em = unknown("em", role="parameter", description="error of the series for m at x0")

_X0 = exact("0.01")


def _tov(k):
    """The rates of a star with e = p + k, where k is the density jump at zero pressure plus 1."""
    # r' = 1, m' = r^2 e, p' = -(e + p)(m + r^3 p) / (r (r - 2 m)), with the radius as the clock.
    return [
        (_r, 1),
        (_m, _r**2 * (_p + k)),
        (_p, -(2 * _p + k) * (_m + _r**3 * _p) / (_r * (_r - 2 * _m))),
    ]


def _start_errors(pb, k):
    """Numbers (lp, hp, lm, hm) that bound the errors of the series, over central pressures up to pb.

    They are the right-hand sides of `the_series_errors_are_bounded`, worked out at the corner
    pb, where each is largest. That theorem checks them against the defining formulas over
    the whole range, so the corner is not trusted.
    """
    x0 = _X0
    d = (2 * pb + k) * (4 * pb + k) * x0**2 / (6 * (1 - 2 * x0**2 * (pb + k) / 3))
    a = (2 * pb + k) * (4 * pb + k) / 3
    w = (pb + k) / 3
    up = a * 2 * x0**2 * w / (1 - 2 * x0**2 * w)
    dn = d * (16 * pb + 6 * k) / 3 - 8 * d**2 / 3
    return (-up * x0**2 / 2, dn * x0**2 / 2, -up * x0**5 / 10, dn * x0**5 / 10)


def _centre_start(k):
    """The start of a star at x0: the series of `the_series_errors_are_bounded`, with its errors."""
    a = (2 * _pc + k) * (4 * _pc + k) / 3
    return [
        _r == _X0,
        _p == _pc - a * _X0**2 / 2 + _ep,
        _m == _X0**3 * (_pc + k) / 3 - a * _X0**5 / 10 + _em,
    ]


# The boxes of central pressure (lo, hi) in which no star is as heavy as L0 (below).
_LIGHTER = [
    ("0.05", "0.065625"),
    ("0.065625", "0.08125"),
    ("0.08125", "0.1125"),
    ("0.1125", "0.14375"),
    ("0.14375", "0.175"),
    ("0.175", "0.20625"),
    ("0.20625", "0.2375"),
    ("0.2375", "0.3"),
    ("0.3", "0.375"),
    ("0.375", "0.45"),
    ("0.45", "0.6"),
    ("0.6", "0.9"),
    ("0.9", "1.2"),
    ("1.2", "1.4"),
    ("1.4", "1.6"),
    ("1.6", "1.8"),
    ("1.8", "1.9"),
    ("1.9", "1.95"),
    ("1.95", "1.99"),
    ("1.9900", "2.0100"),
    ("2.0100", "2.0200"),
    ("2.0200", "2.0250"),
    ("2.0250", "2.0270"),
    ("2.0270", "2.0278"),
    ("2.0278", "2.0282"),
    ("2.0282", "2.0286"),
    ("2.0296", "2.0302"),
    ("2.0302", "2.031"),
    ("2.031", "2.033"),
    ("2.033", "2.037"),
    ("2.037", "2.045"),
    ("2.045", "2.06"),
    ("2.06", "2.1"),
    ("2.1", "2.2"),
    ("2.2", "2.3"),
    ("2.3", "2.4"),
    ("2.4", "2.7"),
    ("2.7", "3"),
    ("3", "3.5"),
    ("3.5", "4"),
    ("4", "4.5"),
    ("4.5", "5.0"),
    ("5.0", "5.5"),
    ("5.5", "6"),
    ("6", "6.5"),
    ("6.5", "7.0"),
    ("7.0", "8.0"),
    ("8.0", "9.0"),
    ("9.0", "10"),
    ("10", "11.25"),
    ("11.25", "12.5"),
    ("12.5", "13.75"),
    ("13.75", "15.0"),
    ("15.0", "16.25"),
    ("16.25", "17.5"),
    ("17.5", "20"),
    ("20", "22.5"),
    ("22.5", "25.0"),
    ("25.0", "27.5"),
    ("27.5", "30.0"),
    ("30.0", "32.5"),
    ("32.5", "35.0"),
    ("35.0", "37.5"),
    ("37.5", "40"),
]


@theorem
def the_series_errors_are_bounded():
    """Series at the centre. Take k = 1 + jump, so that e = p + k near the centre, and a central
    pressure P in the box. With A = (2P + k)(4P + k) / 3, the star has, at x0 = 1/100,

        p = P - A x0^2 / 2 + ep,        m = (P + k) x0^3 / 3 - A x0^5 / 10 + em,

    with ep and em between the bounds below. This is what the theorems about stars assume about
    the start ("at the start" and `given` lines in `totum --evidence`), and this theorem checks
    the arithmetic of its proof over the whole box. The proof, by the integral equations
    m(x) = integral of s^2 (p + k) ds and p(x) = P - integral of p', with w = m / x^3
    and p' = -(2p + k) x (w + p) / (1 - 2 x^2 w) (the star has p' <= 0 and 2 m < x):

    1. p is not increasing, so p <= P, and m <= (P + k) x^3 / 3.
    2. So |p'| <= x (2P + k)((P + k) / 3 + P) / (1 - 2 x^2 (P + k) / 3), and P - p <= D(x),
       with D = (2P + k)(4P + k) x^2 / (6 (1 - 2 x^2 (P + k) / 3)). Then m >= x^3 (P + k - D) / 3.
       (While p >= 0 this holds, and P - D(x0) > 0, so p stays above 0 up to x0.)
    3. With those, |p'| / x lies between A_lo = (2(P - D) + k)(w_lo + P - D) and
       A_hi = (2P + k)(w_hi + P) / (1 - 2 x0^2 w_hi), where w_hi = (P + k) / 3 and
       w_lo = (P + k - D) / 3, all at x0. Integrating, P - A_hi x0^2 / 2 <= p <= P - A_lo x0^2 / 2,
       and, integrating s^2 (p + k), the same with x0^3 / 3 and A x0^5 / 10 for m.

    Steps 1 to 3 are on paper. The theorem below shows the four bounds hold at every P of each
    box, which is the algebra of step 3 after A is taken out of A_hi and A_lo.
    """
    for pa, pb, k in [("2.0286", "2.0290", 1), ("2.0290", "2.0292", 1), ("2.0292", "2.0296", 1)] + [
        (a, b, 1) for a, b in _LIGHTER
    ]:
        pa, pb = exact(pa), exact(pb)
        lp, hp, lm, hm = _start_errors(pb, k)
        x0 = _X0
        with given(_pc >= pa, _pc <= pb):
            d = (2 * _pc + k) * (4 * _pc + k) * x0**2 / (6 * (1 - 2 * x0**2 * (_pc + k) / 3))
            a = (2 * _pc + k) * (4 * _pc + k) / 3
            w_hi = (_pc + k) / 3
            w_lo = (_pc + k - d) / 3
            a_hi = (2 * _pc + k) * (w_hi + _pc) / (1 - 2 * x0**2 * w_hi)
            a_lo = (2 * (_pc - d) + k) * (w_lo + _pc - d)
            show(-lp - (a_hi - a) * x0**2 / 2 >= 0)
            show(hp - (a - a_lo) * x0**2 / 2 >= 0)
            show(-lm - (a_hi - a) * x0**5 / 10 >= 0)
            show(hm - (a - a_lo) * x0**5 / 10 >= 0)
    return True


@theorem
def the_most_compact_star_is_above_0_35404():
    """The star with central pressure 2.0290 to 2.0292 is 0.30177094184 to 0.30177094192 heavy, and 0.35404 to 0.35405 compact."""
    pa, pb = exact("2.0290"), exact("2.0292")
    lp, hp, lm, hm = _start_errors(pb, 1)
    with given(
        _r > 0, _r - 2 * _m > 0, _pc >= pa, _pc <= pb, _ep >= lp, _ep <= hp, _em >= lm, _em <= hm
    ):
        return reaches(
            _tov(1),
            start=_centre_start(1),
            goal=[
                _p == 0,
                _m > exact("0.30177094184"),
                _m < exact("0.30177094192"),
                _m / _r > exact("0.35404"),
                _m / _r < exact("0.35405"),
            ],
            within=3,
            digits=12,
            bends=3,
        )


@theorem
def the_star_just_below_it_is_as_compact():
    """Central pressure 2.0286 to 2.0290: the mass is below 0.30177094215, and C is 0.35403 to 0.35405."""
    pa, pb = exact("2.0286"), exact("2.0290")
    lp, hp, lm, hm = _start_errors(pb, 1)
    with given(
        _r > 0, _r - 2 * _m > 0, _pc >= pa, _pc <= pb, _ep >= lp, _ep <= hp, _em >= lm, _em <= hm
    ):
        return reaches(
            _tov(1),
            start=_centre_start(1),
            goal=[
                _p == 0,
                _m < exact("0.30177094215"),
                _m / _r > exact("0.35403"),
                _m / _r < exact("0.35405"),
            ],
            within=3,
            digits=12,
            bends=3,
        )


@theorem
def the_star_just_above_it_is_as_compact():
    """Central pressure 2.0292 to 2.0296: the mass is below 0.30177094208, and C is 0.35404 to 0.35405."""
    pa, pb = exact("2.0292"), exact("2.0296")
    lp, hp, lm, hm = _start_errors(pb, 1)
    with given(
        _r > 0, _r - 2 * _m > 0, _pc >= pa, _pc <= pb, _ep >= lp, _ep <= hp, _em >= lm, _em <= hm
    ):
        return reaches(
            _tov(1),
            start=_centre_start(1),
            goal=[
                _p == 0,
                _m < exact("0.30177094208"),
                _m / _r > exact("0.35404"),
                _m / _r < exact("0.35405"),
            ],
            within=3,
            digits=12,
            bends=3,
        )


@theorem
def no_central_pressure_between_0_05_and_40_is_heavier():
    """Outside 2.0286 to 2.0296, every star with central pressure from 0.05 to 40 is lighter than 0.30177094184."""
    for pa, pb in _LIGHTER:
        pa, pb = exact(pa), exact(pb)
        lp, hp, lm, hm = _start_errors(pb, 1)
        with given(
            _r > 0,
            _r - 2 * _m > 0,
            _pc >= pa,
            _pc <= pb,
            _ep >= lp,
            _ep <= hp,
            _em >= lm,
            _em <= hm,
        ):
            reaches(
                _tov(1),
                start=_centre_start(1),
                goal=[_p == 0, _m < exact("0.30177094184")],
                within=3,
                digits=12,
                bends=3,
            )
    return True
