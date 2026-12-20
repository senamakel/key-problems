# §21. Neutron stars: how compact can they be?

Compactness is C = GM/(Rc²). Three statements stand in the literature.

1. **Buchdahl (1959).** Every static star with a density that does not rise outwards has
   C ≤ 4/9. Proved.
2. **The causal bound.** If sound never outruns light (dp/dε ≤ 1), then C ≤ 0.3543. This number
   comes from integrating the Tolman–Oppenheimer–Volkoff equations numerically for the "maximally
   compact" matter p = ε − ε₀ (Koranda, Stergioulas & Friedman 1997, ApJ 488, 799; Lattimer &
   Prakash, arXiv:1305.3510). Its value has no proof, nor has the claim that no causal matter
   does better.
3. **The heaviest is the most compact.** arXiv:2510.12870 (2025) conjectures that for every
   equation of state the maximum compactness of the stable stars is reached at the maximum mass,
   and proves it only for special cases.

## Plan

| Step | Question | Status |
| --- | --- | --- |
| 1 | Certify the compactness of the maximally compact star, and its maximum over central pressure | done over 0.05 to 40, see Results |
| 2 | Prove that no causal matter is more compact: reduce to an optimal-control problem and leave a finite residue for the computer | reduced to a three-variable control problem; the barrier function is still to find ([notes](research/causal-bound-proof.md)) |
| 3 | Search equations of state with phase transitions and twin stars for a counterexample to statement 3, then certify one if found | counterexample certified, see Results |

## Results

All in the units of the programs: G = c = 1 and the surface density e0 = 1, with central
pressure in units of e0. Each theorem is proved for every star with a central pressure in a box,
by following the TOV equations in boxes with Totum's `reaches`, and checked again by the
certificate checker. Every one rests on one stated assumption: the series that starts each star
at radius 0.01 (see below). Numbers marked "floats" are exploration, not proof (`scripts/`).

**Step 1, certified: the compactness of the maximally compact causal star** (matter p = e - e0),
`programs/causal_maximum_mass.totum.py`.

| Claim | Certified |
| --- | --- |
| mass of the star with central pressure 2.0290 to 2.0292 | 0.30177094184 to 0.30177094192 |
| its compactness M/R | 0.35404 to 0.35405 |
| every star of central pressure 0.05 to 40, except 2.0286 to 2.0296 | lighter than 0.30177094184 |
| compactness of the heaviest star of central pressure 0.05 to 40 | 0.35403 to 0.35405 |

So the causal bound is reached, and its value is 0.35404, not the 0.3543 that is often quoted
(floats: maximum mass at central pressure 2.029097, C = 0.3540425; 2 G M / R c^2 = 0.70809).

`programs/causal_compactness_peak.totum.py`: the compactness keeps rising beyond the heaviest
star, but only among stars that are unstable. At central pressure 5.209 to 5.211 it is
0.36376045 to 0.36376046 (floats: peak 0.363760451316 at 5.20997), and every star of central
pressure 0.05 to 40 is below 0.3638. So no static star of this matter is more compact than
0.3638, and that is sharp to 4 digits.

**Step 3 (a counterexample), certified: a counterexample to "the most compact stable star is the heaviest"**
(arXiv:2510.12870), `programs/causal_counterexample.totum.py`. Matter e = 1 + p below p = 1/5 and
e = 5 + p above (one jump of 4, sound at light speed on both sides):

| Claim | Certified |
| --- | --- |
| star of central pressure 2.99 to 3.01 | C = 0.2558 to 0.2566, mass 0.1251 to 0.1253 |
| every star of central pressure 0.22 to 50 | lighter than 0.1486 |
| every star of central pressure 0.05 to 0.19 | lighter than 0.1486, C below 0.21 |
| stars of central pressure 0.19 to 0.2 and 0.2006 to 0.22 (the heaviest ones) | C below 0.21 |
| mass at central pressure 2.95 to 2.98, and at 3.02 to 3.05 | below 0.12506, and above 0.12532 |

Masses are scaled by sqrt(4 pi e0), so 0.1253 is 0.03535 in the units of the floats below.
The heaviest star (mass about 0.1514) has C below 0.21, and the star of central pressure 3 is
lighter, has C above 0.2558, and sits on a rising part of the mass curve: a stable star more
compact than the heaviest one, by 0.05 or more.

**What the proofs assume, and what is open.**

* The start of each star. The centre is a singular point of the equations, so each star is
  followed from radius 0.01, from a series with a remainder. The remainder is bounded by a paper
  proof (`the_series_errors_are_bounded` in each program: its docstring), whose algebra Totum
  checks over each box. The bounds appear in `totum --evidence` as `given` lines. Totum has no
  word yet for a motion that starts at a regular singular point; that is a capability for
  Totum itself (a contraction argument on the integral equations), and with it this assumption
  goes away.
* Central pressures outside the covers (below 0.05 and above 40 or 50) and, for the
  counterexample, in the sliver from 0.2 to 0.2006.
* "Stable" is the static test, a mass that rises with central pressure. It is shown by a rise
  between two boxes, not by a derivative, so a wiggle inside a box is not excluded. For the jump
  used, the literature says no dynamical effect changes it (Haensel, Zdunik and Schaeffer 1986).
  The fundamental radial mode agrees (floats): at central pressure 3, ω₀² = +12.3 when matter
  converts quickly at the jump and +60.8 when it converts slowly, in units of e0. Those equations
  and junction conditions were written from memory, and validated on single-phase stars, where
  ω₀² crosses zero at the maximum mass ([report](research/max-mass-conjecture.md)).
* Whether a stable third family counts at all: arXiv:2510.12870 describes one branch ending at
  the maximum mass. Along that first branch, none of 3000 random causal equations of state broke
  the conjecture (floats).
* Step 2 (that no causal matter is more compact) is not proved. Every paper found calls the
  causal bound unproved: Urbano & Veermäe (2018), Rezzolla & Ecker (2025), and Fujisawa et al.
  (2015), whose argument is local ([notes](research/causal-bound-proof.md)).

Each program takes about 12 minutes on one core and writes a proof file of 90 to 110 MB.
