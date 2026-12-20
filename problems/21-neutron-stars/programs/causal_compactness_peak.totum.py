"""How compact can a causal star be at all? Ginzburg, Key Problems, section 21.

Buchdahl (1959) proves that no static star is more compact than 4/9. Matter that is causal (sound
no faster than light) does better still, and the matter with the highest compactness is
p = e - e0, as in `causal_maximum_mass`. Its stars are followed here for every central pressure
in a range, to show how high the compactness of any of them goes, not only the heaviest.

By floats the compactness rises with the central pressure beyond the heaviest star
(0.354042 at 2.029) to a peak 0.363760451316 at central pressure 5.20997, and then falls and
spirals (Koranda, Stergioulas and Friedman 1997, ApJ 488, 799). Stars past the heaviest are
unstable to radial collapse, so 0.3543 or 0.3540 is the bound for stable stars and 0.3638 for
every static one in this family. The units, the scale, and the start of each star are as in
`causal_maximum_mass`.

What is proved (central pressures in units of e0):

* `the_peak_of_the_compactness_is_0_36376045`: at central pressure 5.209 to 5.211, C is
  0.36376045 to 0.36376046.
* `no_star_from_0_05_to_40_is_more_compact_than_0_3638`: every star of central pressure
  0.05 to 40 has C below 0.3638.

Not proved: the stars of central pressure below 0.05 and above 40. Floats give C = 0.346 at 30
and 0.312 at 100, falling.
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


# Boxes of central pressure that cover 0.05 to 40.
_COVER = [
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
    ("1.2", "1.6"),
    ("1.6", "2"),
    ("2", "2.5"),
    ("2.5", "3"),
    ("3", "3.5"),
    ("3.5", "4"),
    ("4", "4.25"),
    ("4.25", "4.5"),
    ("4.5", "4.75"),
    ("4.75", "5"),
    ("5", "5.1"),
    ("5.1", "5.3"),
    ("5.3", "5.5"),
    ("5.5", "5.75"),
    ("5.75", "6"),
    ("6", "6.5"),
    ("6.5", "7"),
    ("7", "8"),
    ("8", "9.0"),
    ("9.0", "10"),
    ("10", "11.0"),
    ("11.0", "12.0"),
    ("12.0", "13.0"),
    ("13.0", "14"),
    ("14", "15.5"),
    ("15.5", "17.0"),
    ("17.0", "18.5"),
    ("18.5", "20"),
    ("20", "22.5"),
    ("22.5", "25.0"),
    ("25.0", "27.5"),
    ("27.5", "30"),
    ("30", "32.5"),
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
    for pa, pb, k in [("5.209", "5.211", 1)] + [(a, b, 1) for a, b in _COVER]:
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
def the_peak_of_the_compactness_is_0_36376045():
    """The star with central pressure 5.209 to 5.211 has compactness 0.36376045 to 0.36376046."""
    pa, pb = exact("5.209"), exact("5.211")
    lp, hp, lm, hm = _start_errors(pb, 1)
    with given(
        _r > 0, _r - 2 * _m > 0, _pc >= pa, _pc <= pb, _ep >= lp, _ep <= hp, _em >= lm, _em <= hm
    ):
        return reaches(
            _tov(1),
            start=_centre_start(1),
            goal=[_p == 0, _m / _r > exact("0.36376045"), _m / _r < exact("0.36376046")],
            within=3,
            digits=12,
            bends=3,
        )


@theorem
def no_star_from_0_05_to_40_is_more_compact_than_0_3638():
    """Every star of central pressure 0.05 to 40 has a compactness below 0.3638."""
    for pa, pb in _COVER:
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
                goal=[_p == 0, _m / _r < exact("0.3638")],
                within=3,
                digits=12,
                bends=3,
            )
    return True
