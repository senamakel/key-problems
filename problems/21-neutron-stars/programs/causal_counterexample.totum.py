"""A causal star more compact than the heaviest one: a counterexample to a conjecture. Ginzburg, section 21.

Rezzolla and Ecker (2025, arXiv:2510.12870; SciPost Phys. 20, 014) conjecture that, for any
equation of state, the most compact stable star is the heaviest one (the TOV limit: dM/dr_c = 0).
It is proved there only for special cases. Here is a causal equation of state for which a star
that is stable by the usual static test (its mass rises with its central pressure) is much more
compact than the heaviest star. In units where the surface density is e0 = 1 and G = c = 1,

    e = 1 + p        for p < 1/5,
    e = 5 + p        for p >= 1/5,

a jump of 4 in density at the pressure 1/5, and sound at the speed of light on both sides.
Floats give: the heaviest star has central pressure 1/5 from below, mass 0.0426898, radius
0.2116926 and C = 0.20166; the star of central pressure 3 has mass 0.0353149, radius 0.1378428,
C = 0.25620, and dM/dp_c = 2.2e-3 > 0 there (a third family of stars).

The scale is as in `causal_maximum_mass`: radius and mass times sqrt(4 pi e0), which removes pi.
Each star is followed from x0 = 1/100 by a series at the centre (`emerges`), through its dense
core to the pressure 1/5, and then through the outer layer, which is a star of the first equation
of state, from that place to the surface. The three pieces are three theorems, put together by
`handed_over`: each starts from what the one before it shows, and the checker asks that it does.

What is proved, in units of e0:

* `a_third_family_star_is_more_compact_than_0_2558`: central pressure 2.99 to 3.01 gives C of
  0.2558 to 0.2566. That is more than 0.25.
* `the_first_branch_is_less_compact_than_0_21`: every star of central pressure 0.05 to 0.19 has a
  mass below 0.1486 and C below 0.21, and `the_stars_just_below_the_jump...` and
  `the_stars_just_above_the_jump...` show C below 0.21 for 0.19 to 0.2 and 0.2006 to 0.22.
* `the_third_family_is_lighter_than_0_1486`: central pressures 0.22 to 50: mass below 0.1486.
  So every star in the range that is as heavy as 0.1486 has central pressure between 0.19
  and 0.22, and is less compact than 0.21. The star at 3 has a mass of 0.1251 to 0.1253.
* `the_mass_rises_through_central_pressure_3`: at central pressure 2.95 to 2.98 the mass is
  below 0.12506, and at 3.02 to 3.05 it is above 0.12532.

Not proved: stars of central pressure above 50 and below 0.05; central pressures in (0.2, 0.2006),
a sliver where the dense core is too small for the start of the series at x0 = 1/100; and a
derivative, rather than the rise between two boxes, for stability: the mass could in principle
fall and rise again inside a box. The static test dM/dp_c > 0 is a necessary condition for
radial stability and, for a jump this large, no dynamical condition changes it (Haensel,
Zdunik and Schaeffer 1986; Seidov 1971): that is by the literature, not proved here.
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


# Central pressure boxes below the jump that are followed through the first equation of state.
_FIRST = [
    ("0.05", "0.0625"),
    ("0.0625", "0.075"),
    ("0.075", "0.1"),
    ("0.1", "0.14"),
    ("0.14", "0.17"),
    ("0.17", "0.19"),
]

# Boxes above it: (pressure lo, hi, then the box of (r, m) at the jump).
_THIRD = [
    ("0.22", "0.22125", "0.061340", "0.063220", "0.000400", "0.000439"),
    ("0.22125", "0.2225", "0.063200", "0.065010", "0.000438", "0.000477"),
    ("0.2225", "0.225", "0.064900", "0.068500", "0.000476", "0.000557"),
    ("0.225", "0.2275", "0.068400", "0.071800", "0.000556", "0.000641"),
    ("0.2275", "0.23", "0.071700", "0.074900", "0.000639", "0.000728"),
    ("0.23", "0.235", "0.074800", "0.080700", "0.000725", "0.000911"),
    ("0.235", "0.24", "0.080600", "0.086100", "0.000909", "0.001107"),
    ("0.24", "0.25", "0.086000", "0.095900", "0.001100", "0.001530"),
    ("0.25", "0.26", "0.095700", "0.104600", "0.001520", "0.001990"),
    ("0.26", "0.27", "0.104400", "0.112400", "0.001970", "0.002470"),
    ("0.27", "0.28", "0.112300", "0.119700", "0.002460", "0.002990"),
    ("0.28", "0.3", "0.119500", "0.132800", "0.002960", "0.004070"),
    ("0.3", "0.325", "0.132500", "0.147000", "0.004050", "0.005530"),
    ("0.325", "0.35", "0.146600", "0.159300", "0.005510", "0.007060"),
    ("0.35", "0.375", "0.159000", "0.170300", "0.007040", "0.008640"),
    ("0.375", "0.4", "0.170000", "0.180200", "0.008630", "0.010270"),
    ("0.4", "0.45", "0.180000", "0.197800", "0.010200", "0.013600"),
    ("0.45", "0.5", "0.197400", "0.212600", "0.013500", "0.017000"),
    ("0.5", "0.575", "0.212200", "0.231500", "0.016900", "0.022000"),
    ("0.575", "0.65", "0.230900", "0.246900", "0.021900", "0.026900"),
    ("0.65", "0.725", "0.246500", "0.260000", "0.026800", "0.031600"),
    ("0.725", "0.8", "0.259600", "0.271300", "0.031500", "0.036100"),
    ("0.8", "0.85", "0.271000", "0.277900", "0.036000", "0.039000"),
    ("0.85", "0.9", "0.277700", "0.284100", "0.038900", "0.041800"),
    ("0.9", "1.0", "0.283900", "0.295100", "0.041700", "0.047100"),
    ("1.0", "1.1", "0.294800", "0.304300", "0.046900", "0.052000"),
    ("1.1", "1.2", "0.304000", "0.312300", "0.051800", "0.056500"),
    ("1.2", "1.3", "0.312000", "0.319200", "0.056400", "0.060800"),
    ("1.3", "1.4", "0.319000", "0.325300", "0.060600", "0.064700"),
    ("1.4", "1.5", "0.325100", "0.330600", "0.064600", "0.068300"),
    ("1.5", "1.6", "0.330400", "0.335300", "0.068200", "0.071700"),
    ("1.6", "1.8", "0.335100", "0.343400", "0.071600", "0.077900"),
    ("1.8", "2", "0.343100", "0.349700", "0.077600", "0.083100"),
    ("2", "2.25", "0.349400", "0.355900", "0.082900", "0.088800"),
    ("2.25", "2.5", "0.355600", "0.360700", "0.088600", "0.093600"),
    ("2.5", "2.9", "0.360500", "0.366500", "0.093400", "0.100000"),
    ("2.9", "3.1", "0.366100", "0.368300", "0.099700", "0.102500"),
    ("3.1", "3.55", "0.368200", "0.371900", "0.102300", "0.107500"),
    ("3.55", "4", "0.371600", "0.374000", "0.107200", "0.111300"),
    ("4", "5.0", "0.373500", "0.376700", "0.110900", "0.117800"),
    ("5.0", "6", "0.375870", "0.376230", "0.117100", "0.121200"),
    ("6", "8", "0.372500", "0.377000", "0.120400", "0.125700"),
    ("8", "10", "0.369100", "0.373600", "0.124580", "0.126560"),
    ("10", "12.0", "0.364900", "0.369700", "0.126030", "0.126840"),
    ("12.0", "14", "0.361100", "0.365500", "0.126270", "0.126730"),
    ("14", "17.0", "0.355400", "0.361700", "0.125330", "0.126650"),
    ("17.0", "20", "0.350500", "0.356300", "0.124250", "0.125820"),
    ("20", "22.5", "0.347000", "0.351300", "0.123380", "0.124650"),
    ("22.5", "25.0", "0.344000", "0.347500", "0.122520", "0.123570"),
    ("25.0", "30", "0.338000", "0.344400", "0.120500", "0.122800"),
    ("30", "35.0", "0.333300", "0.338700", "0.118820", "0.120820"),
    ("35.0", "40.0", "0.329300", "0.334000", "0.117240", "0.119110"),
    ("40.0", "45.0", "0.325700", "0.330200", "0.115720", "0.117650"),
    ("45.0", "50", "0.323000", "0.326500", "0.114600", "0.116060"),
]

_JUST_ABOVE = [
    ("0.2006", "0.2007375", "0.010710", "0.011900", "0.000002", "0.000003"),
    ("0.2007375", "0.200875", "0.011880", "0.012960", "0.000002", "0.000004"),
    ("0.200875", "0.2010125", "0.012940", "0.013940", "0.000003", "0.000005"),
    ("0.2010125", "0.20115", "0.013910", "0.014850", "0.000004", "0.000006"),
    ("0.20115", "0.201425", "0.014830", "0.016540", "0.000005", "0.000008"),
    ("0.201425", "0.2017", "0.016510", "0.018060", "0.000007", "0.000011"),
    ("0.2017", "0.201975", "0.018030", "0.019450", "0.000010", "0.000013"),
    ("0.201975", "0.20225", "0.019430", "0.020760", "0.000012", "0.000016"),
    ("0.20225", "0.202525", "0.020730", "0.021980", "0.000015", "0.000019"),
    ("0.202525", "0.2028", "0.021960", "0.023140", "0.000018", "0.000022"),
    ("0.2028", "0.20335", "0.023100", "0.025400", "0.000021", "0.000029"),
    ("0.20335", "0.2039", "0.025200", "0.027400", "0.000027", "0.000036"),
    ("0.2039", "0.205", "0.027200", "0.031000", "0.000034", "0.000052"),
    ("0.205", "0.205625", "0.030870", "0.032760", "0.000050", "0.000061"),
    ("0.205625", "0.20625", "0.032740", "0.034520", "0.000060", "0.000072"),
    ("0.20625", "0.2075", "0.034500", "0.037900", "0.000070", "0.000094"),
    ("0.2075", "0.20875", "0.037700", "0.040900", "0.000093", "0.000118"),
    ("0.20875", "0.21", "0.040700", "0.043600", "0.000117", "0.000144"),
    ("0.21", "0.21125", "0.043500", "0.046300", "0.000143", "0.000171"),
    ("0.21125", "0.2125", "0.046100", "0.048700", "0.000170", "0.000200"),
    ("0.2125", "0.215", "0.048600", "0.053400", "0.000199", "0.000263"),
    ("0.215", "0.2175", "0.053200", "0.057500", "0.000261", "0.000330"),
    ("0.2175", "0.22", "0.057400", "0.061400", "0.000328", "0.000401"),
]


def _series(k):
    """The series of the star at its centre, to the powers of r that its rates need."""
    a = (2 * _pc + k) * (4 * _pc + k) / 3
    return [(_p, _pc - a * _r**2 / 2), (_m, _r**3 * (_pc + k) / 3 - a * _r**5 / 10)]


@theorem
def the_first_branch_is_less_compact_than_0_21_at_the_centre():
    """The series at the centre, to the radius 1/100: what it leaves out is bounded."""

    for pa, pb in _FIRST:
        pa, pb = exact(pa), exact(pb)
        lp, hp, lm, hm = _start_errors(pb, 1)
        with given(_pc >= pa, _pc <= pb, _r > 0, _r - 2 * _m > 0):
            emerges(
                _tov(1),
                clock=_r,
                series=_series(1),
                until=_X0,
                remainders=[(_p, _ep), (_m, _em)],
                goal=[_ep >= lp, _ep <= hp, _em >= lm, _em <= hm],
            )
    return True


@theorem
def the_first_branch_is_less_compact_than_0_21_outward():
    """The star from the radius 1/100 outwards."""

    for pa, pb in _FIRST:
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
                goal=[_p == 0, _m < exact("0.1486"), _m < exact("0.21") * _r],
                within=3,
                digits=12,
                bends=3,
            )
    return True


@theorem
def the_first_branch_is_less_compact_than_0_21():
    """Every star of central pressure 0.05 to 0.19 has a mass below 0.1486 and a compactness below 0.21."""
    return handed_over(
        the_first_branch_is_less_compact_than_0_21_at_the_centre,
        the_first_branch_is_less_compact_than_0_21_outward,
    )


@theorem
def the_stars_just_below_the_jump_are_lighter_than_0_1487_at_the_centre():
    """The series at the centre, to the radius 1/100: what it leaves out is bounded."""

    pa, pb = exact("0.19"), exact("0.195")
    lp, hp, lm, hm = _start_errors(pb, 1)
    with given(_pc >= pa, _pc <= pb, _r > 0, _r - 2 * _m > 0):
        return emerges(
            _tov(1),
            clock=_r,
            series=_series(1),
            until=_X0,
            remainders=[(_p, _ep), (_m, _em)],
            goal=[_ep >= lp, _ep <= hp, _em >= lm, _em <= hm],
        )


@theorem
def the_stars_just_below_the_jump_are_lighter_than_0_1487_outward():
    """The star from the radius 1/100 outwards."""

    pa, pb = exact("0.19"), exact("0.195")
    lp, hp, lm, hm = _start_errors(pb, 1)
    with given(
        _r > 0, _r - 2 * _m > 0, _pc >= pa, _pc <= pb, _ep >= lp, _ep <= hp, _em >= lm, _em <= hm
    ):
        return reaches(
            _tov(1),
            start=_centre_start(1),
            goal=[_p == 0, _m < exact("0.1487"), _m < exact("0.21") * _r],
            within=3,
            digits=12,
            bends=3,
        )


@theorem
def the_stars_just_below_the_jump_are_lighter_than_0_1487():
    """Central pressure 0.19 to 0.195: the mass is below 0.1487 and the compactness is below 0.21."""
    return handed_over(
        the_stars_just_below_the_jump_are_lighter_than_0_1487_at_the_centre,
        the_stars_just_below_the_jump_are_lighter_than_0_1487_outward,
    )


@theorem
def the_star_at_the_jump_is_about_0_2_compact_at_the_centre():
    """The series at the centre, to the radius 1/100: what it leaves out is bounded."""

    pa, pb = exact("0.195"), exact("0.2")
    lp, hp, lm, hm = _start_errors(pb, 1)
    with given(_pc >= pa, _pc <= pb, _r > 0, _r - 2 * _m > 0):
        return emerges(
            _tov(1),
            clock=_r,
            series=_series(1),
            until=_X0,
            remainders=[(_p, _ep), (_m, _em)],
            goal=[_ep >= lp, _ep <= hp, _em >= lm, _em <= hm],
        )


@theorem
def the_star_at_the_jump_is_about_0_2_compact_outward():
    """The star from the radius 1/100 outwards."""

    pa, pb = exact("0.195"), exact("0.2")
    lp, hp, lm, hm = _start_errors(pb, 1)
    with given(
        _r > 0, _r - 2 * _m > 0, _pc >= pa, _pc <= pb, _ep >= lp, _ep <= hp, _em >= lm, _em <= hm
    ):
        return reaches(
            _tov(1),
            start=_centre_start(1),
            goal=[
                _p == 0,
                _m > exact("0.1486"),
                _m < exact("0.1514"),
                _m > exact("0.1991") * _r,
                _m < exact("0.2017") * _r,
            ],
            within=3,
            digits=12,
            bends=3,
        )


@theorem
def the_star_at_the_jump_is_about_0_2_compact():
    """Central pressure 0.195 to 0.2, the heaviest stars: mass 0.1486 to 0.1514, compactness 0.1991 to 0.2017."""
    return handed_over(
        the_star_at_the_jump_is_about_0_2_compact_at_the_centre,
        the_star_at_the_jump_is_about_0_2_compact_outward,
    )


@theorem
def the_stars_just_above_the_jump_are_less_compact_than_0_21_at_the_centre():
    """The series at the centre, to the radius 1/100: what it leaves out is bounded."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in _JUST_ABOVE:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        lp, hp, lm, hm = _start_errors(pb, 5)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
        with given(_pc >= pa, _pc <= pb, _r > 0, _r - 2 * _m > 0):
            emerges(
                _tov(5),
                clock=_r,
                series=_series(5),
                until=_X0,
                remainders=[(_p, _ep), (_m, _em)],
                goal=[_ep >= lp, _ep <= hp, _em >= lm, _em <= hm],
            )
    return True


@theorem
def the_stars_just_above_the_jump_are_less_compact_than_0_21_to_the_jump():
    """The core, from the radius 1/100 down to the jump."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in _JUST_ABOVE:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        lp, hp, lm, hm = _start_errors(pb, 5)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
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
                _tov(5),
                start=_centre_start(5),
                goal=[_p == exact("0.2"), _r >= r_lo, _r <= r_hi, _m >= m_lo, _m <= m_hi],
                within=3,
                digits=12,
                bends=3,
            )
    return True


@theorem
def the_stars_just_above_the_jump_are_less_compact_than_0_21_through_the_outer_layer():
    """The outer layer, from the jump to the surface, from the box that the core ends in."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in _JUST_ABOVE:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
        with given(_r > 0, _r - 2 * _m > 0):
            reaches(
                _tov(1),
                start=[_p == exact("0.2"), _r >= r_lo, _r <= r_hi, _m >= m_lo, _m <= m_hi],
                goal=[_p == 0, _m < exact("0.21") * _r],
                within=3,
                digits=12,
                bends=3,
            )
    return True


@theorem
def the_stars_just_above_the_jump_are_less_compact_than_0_21():
    """Central pressure 0.2006 to 0.22: the compactness is below 0.21."""
    return handed_over(
        the_stars_just_above_the_jump_are_less_compact_than_0_21_at_the_centre,
        handed_over(
            the_stars_just_above_the_jump_are_less_compact_than_0_21_to_the_jump,
            the_stars_just_above_the_jump_are_less_compact_than_0_21_through_the_outer_layer,
        ),
    )


@theorem
def the_third_family_is_lighter_than_0_1486_at_the_centre():
    """The series at the centre, to the radius 1/100: what it leaves out is bounded."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in _THIRD:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        lp, hp, lm, hm = _start_errors(pb, 5)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
        with given(_pc >= pa, _pc <= pb, _r > 0, _r - 2 * _m > 0):
            emerges(
                _tov(5),
                clock=_r,
                series=_series(5),
                until=_X0,
                remainders=[(_p, _ep), (_m, _em)],
                goal=[_ep >= lp, _ep <= hp, _em >= lm, _em <= hm],
            )
    return True


@theorem
def the_third_family_is_lighter_than_0_1486_to_the_jump():
    """The core, from the radius 1/100 down to the jump."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in _THIRD:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        lp, hp, lm, hm = _start_errors(pb, 5)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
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
                _tov(5),
                start=_centre_start(5),
                goal=[_p == exact("0.2"), _r >= r_lo, _r <= r_hi, _m >= m_lo, _m <= m_hi],
                within=3,
                digits=12,
                bends=3,
            )
    return True


@theorem
def the_third_family_is_lighter_than_0_1486_through_the_outer_layer():
    """The outer layer, from the jump to the surface, from the box that the core ends in."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in _THIRD:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
        with given(_r > 0, _r - 2 * _m > 0):
            reaches(
                _tov(1),
                start=[_p == exact("0.2"), _r >= r_lo, _r <= r_hi, _m >= m_lo, _m <= m_hi],
                goal=[_p == 0, _m < exact("0.1486")],
                within=3,
                digits=12,
                bends=3,
            )
    return True


@theorem
def the_third_family_is_lighter_than_0_1486():
    """Central pressure 0.22 to 50: the mass is below 0.1486."""
    return handed_over(
        the_third_family_is_lighter_than_0_1486_at_the_centre,
        handed_over(
            the_third_family_is_lighter_than_0_1486_to_the_jump,
            the_third_family_is_lighter_than_0_1486_through_the_outer_layer,
        ),
    )


@theorem
def a_third_family_star_is_more_compact_than_0_2558_at_the_centre():
    """The series at the centre, to the radius 1/100: what it leaves out is bounded."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in [
        ("2.99", "3.01", "0.367130", "0.367350", "0.100960", "0.101230")
    ]:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        lp, hp, lm, hm = _start_errors(pb, 5)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
        with given(_pc >= pa, _pc <= pb, _r > 0, _r - 2 * _m > 0):
            emerges(
                _tov(5),
                clock=_r,
                series=_series(5),
                until=_X0,
                remainders=[(_p, _ep), (_m, _em)],
                goal=[_ep >= lp, _ep <= hp, _em >= lm, _em <= hm],
            )
    return True


@theorem
def a_third_family_star_is_more_compact_than_0_2558_to_the_jump():
    """The core, from the radius 1/100 down to the jump."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in [
        ("2.99", "3.01", "0.367130", "0.367350", "0.100960", "0.101230")
    ]:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        lp, hp, lm, hm = _start_errors(pb, 5)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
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
                _tov(5),
                start=_centre_start(5),
                goal=[_p == exact("0.2"), _r >= r_lo, _r <= r_hi, _m >= m_lo, _m <= m_hi],
                within=3,
                digits=12,
                bends=3,
            )
    return True


@theorem
def a_third_family_star_is_more_compact_than_0_2558_through_the_outer_layer():
    """The outer layer, from the jump to the surface, from the box that the core ends in."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in [
        ("2.99", "3.01", "0.367130", "0.367350", "0.100960", "0.101230")
    ]:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
        with given(_r > 0, _r - 2 * _m > 0):
            reaches(
                _tov(1),
                start=[_p == exact("0.2"), _r >= r_lo, _r <= r_hi, _m >= m_lo, _m <= m_hi],
                goal=[
                    _p == 0,
                    _m > exact("0.2558") * _r,
                    _m < exact("0.2566") * _r,
                    _m > exact("0.1251"),
                    _m < exact("0.1253"),
                ],
                within=3,
                digits=12,
                bends=3,
            )
    return True


@theorem
def a_third_family_star_is_more_compact_than_0_2558():
    """Central pressure 2.99 to 3.01: the compactness is above 0.2558, below 0.2566, and the mass is 0.1251 to 0.1253."""
    return handed_over(
        a_third_family_star_is_more_compact_than_0_2558_at_the_centre,
        handed_over(
            a_third_family_star_is_more_compact_than_0_2558_to_the_jump,
            a_third_family_star_is_more_compact_than_0_2558_through_the_outer_layer,
        ),
    )


@theorem
def the_mass_below_central_pressure_3_is_less_than_0_12506_at_the_centre():
    """The series at the centre, to the radius 1/100: what it leaves out is bounded."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in [
        ("2.95", "2.98", "0.366700", "0.367040", "0.100430", "0.100840")
    ]:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        lp, hp, lm, hm = _start_errors(pb, 5)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
        with given(_pc >= pa, _pc <= pb, _r > 0, _r - 2 * _m > 0):
            emerges(
                _tov(5),
                clock=_r,
                series=_series(5),
                until=_X0,
                remainders=[(_p, _ep), (_m, _em)],
                goal=[_ep >= lp, _ep <= hp, _em >= lm, _em <= hm],
            )
    return True


@theorem
def the_mass_below_central_pressure_3_is_less_than_0_12506_to_the_jump():
    """The core, from the radius 1/100 down to the jump."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in [
        ("2.95", "2.98", "0.366700", "0.367040", "0.100430", "0.100840")
    ]:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        lp, hp, lm, hm = _start_errors(pb, 5)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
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
                _tov(5),
                start=_centre_start(5),
                goal=[_p == exact("0.2"), _r >= r_lo, _r <= r_hi, _m >= m_lo, _m <= m_hi],
                within=3,
                digits=12,
                bends=3,
            )
    return True


@theorem
def the_mass_below_central_pressure_3_is_less_than_0_12506_through_the_outer_layer():
    """The outer layer, from the jump to the surface, from the box that the core ends in."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in [
        ("2.95", "2.98", "0.366700", "0.367040", "0.100430", "0.100840")
    ]:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
        with given(_r > 0, _r - 2 * _m > 0):
            reaches(
                _tov(1),
                start=[_p == exact("0.2"), _r >= r_lo, _r <= r_hi, _m >= m_lo, _m <= m_hi],
                goal=[_p == 0, _m < exact("0.12506")],
                within=3,
                digits=12,
                bends=3,
            )
    return True


@theorem
def the_mass_below_central_pressure_3_is_less_than_0_12506():
    """Central pressure 2.95 to 2.98: the mass is below 0.12506."""
    return handed_over(
        the_mass_below_central_pressure_3_is_less_than_0_12506_at_the_centre,
        handed_over(
            the_mass_below_central_pressure_3_is_less_than_0_12506_to_the_jump,
            the_mass_below_central_pressure_3_is_less_than_0_12506_through_the_outer_layer,
        ),
    )


@theorem
def the_mass_above_central_pressure_3_is_more_than_0_12532_at_the_centre():
    """The series at the centre, to the radius 1/100: what it leaves out is bounded."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in [
        ("3.02", "3.05", "0.367440", "0.367760", "0.101350", "0.101750")
    ]:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        lp, hp, lm, hm = _start_errors(pb, 5)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
        with given(_pc >= pa, _pc <= pb, _r > 0, _r - 2 * _m > 0):
            emerges(
                _tov(5),
                clock=_r,
                series=_series(5),
                until=_X0,
                remainders=[(_p, _ep), (_m, _em)],
                goal=[_ep >= lp, _ep <= hp, _em >= lm, _em <= hm],
            )
    return True


@theorem
def the_mass_above_central_pressure_3_is_more_than_0_12532_to_the_jump():
    """The core, from the radius 1/100 down to the jump."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in [
        ("3.02", "3.05", "0.367440", "0.367760", "0.101350", "0.101750")
    ]:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        lp, hp, lm, hm = _start_errors(pb, 5)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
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
                _tov(5),
                start=_centre_start(5),
                goal=[_p == exact("0.2"), _r >= r_lo, _r <= r_hi, _m >= m_lo, _m <= m_hi],
                within=3,
                digits=12,
                bends=3,
            )
    return True


@theorem
def the_mass_above_central_pressure_3_is_more_than_0_12532_through_the_outer_layer():
    """The outer layer, from the jump to the surface, from the box that the core ends in."""

    for pa, pb, r_lo, r_hi, m_lo, m_hi in [
        ("3.02", "3.05", "0.367440", "0.367760", "0.101350", "0.101750")
    ]:
        pa, pb = exact(pa), exact(pb)
        r_lo, r_hi, m_lo, m_hi = exact(r_lo), exact(r_hi), exact(m_lo), exact(m_hi)
        # The core, down to the jump at p = 1/5: where it ends is in the box (r, m) below.
        with given(_r > 0, _r - 2 * _m > 0):
            reaches(
                _tov(1),
                start=[_p == exact("0.2"), _r >= r_lo, _r <= r_hi, _m >= m_lo, _m <= m_hi],
                goal=[_p == 0, _m > exact("0.12532")],
                within=3,
                digits=12,
                bends=3,
            )
    return True


@theorem
def the_mass_above_central_pressure_3_is_more_than_0_12532():
    """Central pressure 3.02 to 3.05: the mass is above 0.12532."""
    return handed_over(
        the_mass_above_central_pressure_3_is_more_than_0_12532_at_the_centre,
        handed_over(
            the_mass_above_central_pressure_3_is_more_than_0_12532_to_the_jump,
            the_mass_above_central_pressure_3_is_more_than_0_12532_through_the_outer_layer,
        ),
    )
