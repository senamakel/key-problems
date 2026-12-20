> Numerical exploration, not proofs. Floating-point (scipy) results; nothing here is certified.

# Max-compactness conjecture (arXiv:2510.12870): numerical exploration

NUMERICAL EXPLORATION, NOT PROOFS. Floats (scipy DOP853), G=c=1, units where the surface energy density eps0 = 1.

## 1. The conjecture, precisely (Rezzolla & Ecker, SciPost Phys. 20, 014 (2026); v2 31 Dec 2025)
- Eq. (7): C_max = C_TOV := M_TOV/R_TOV. "For any given EOS, the maximum compactness is attained by the star with the maximum mass" of "the sequence of nonrotating configurations".
- Eq. (8), offered as a stronger sufficient statement: dC/dM = (1/R)(1 - dlnR/dlnM) >= 0, i.e. C monotone in M.
- Proved only for constant density, generalised Tolman VII (dlnR/dlnM = 1/3), and the ansatz M=k1 R^p (M<=M*), M=k2 R^-q (M>=M*) with p>=1, q>0 (App. A; "only a sufficient condition"; C0 junction). "A rigorous analytical proof is lacking."
- Family: one-parameter family in central energy density; "stable" is never defined (no dM/dpc criterion). The text says configurations beyond M_TOV are on the "unstable branch", i.e. the picture is ONE branch ending at M_TOV. Twin stars / third families are NOT discussed. Eq. (8) is a single-valued R(M), which fails on a twin sequence.
- EOS: ~2e8 models from a sound-speed parameterisation with cs^2 in [0,1] (causal), pQCD at ~40 ns, astrophysical constraints (1.6e7 survive). Strong first-order PTs are "not explicitly introduced", but they say near-PT EOS arise and, using Tan et al.'s set, "results apply unchanged". Maximally compact EOS: Haensel-Zdunik cs=1 gives C ~ 0.3543 (their quote).
- Follow-ups: searched (web, 2025-26); found no proof and no counterexample paper. Only a referee remark (1/3 bound only for isotropic EOS) and arXiv:2512.24194 (anisotropy). Search tool is shallow, so not exhaustive.

## 2. Reading matters
(A) Whole stable set (including a stable third family): conjecture FALSE, large margin (below).
(B) Single first branch, from low pc up to the first maximum of M(pc): 0 violations in 3000 random EOS (below). Local reason: dC/dpc = (R dM/dpc - M dR/dpc)/R^2, so at dM/dpc=0 the sign is -M R'(pc)/R^2: C is stationary-maximal there iff R decreases with pc, which held in every case.
(C) "Global M-max star" vs "max C over all stable": violated whenever the global M-max is on the hadronic branch and a third family is stable (twins). If the third family is the one with global max M, no violation seen.

## 3. Method
TOV in r: y=(p,m); series start r0=1e-9/sqrt(eps_c), pressure-threshold events at each phase transition (jump), surface at p=0. rtol 1e-9..1e-13, DOP853. Second method: p as independent variable (dr/dp, dm/dp), series start p=pc(1-1e-10), no event location, DOP853 and Radau (tov.star2). Stability: static criterion dM/dpc > 0 (Harrison-Wheeler/Zeldovich; Seidov 1971 for jumps). Sharp-jump caveat: for rapid conversion, hadronic stars at/just beyond onset with small core can be dynamically unstable even when dM/dpc>0, and for slow conversion extra near-onset stars can be stable (Haensel-Zdunik-Schaeffer 1986; Pereira, Flores, Lugones 2018 ApJ 860 12; from memory, not re-checked). Here the jump is large (Delta eps = 4 > eps_t/2+3p_t/2 = 0.9) so there is no stable near-onset core branch under either criterion, and the counterexample star sits deep in the third branch (core is most of the star), where both criteria agree. Extra stars deemed stable under slow conversion could only RAISE the max C, never lower it.

Sanity (sanity.py): 
- p = eps - eps0: C_TOV = 0.354042 (pc=2.02910 eps0, M=0.0851280 eps0^-1/2, R=0.240446, 1/C = 2.8246), identical by both methods to 1e-8. The task's 0.3543 is 8e-4 off; 0.3540 matches the textbook R_min=2.83 GM/c^2 (Lattimer-Prakash), so I treat 0.3543 as a rounded/other-definition quote.
- Constant density (eps = 1 + p/1e12): pc/eps vs Schwarzschild interior (1-sqrt(1-2C))/(3sqrt(1-2C)-1): agree to 1e-14 relative at C=0.002...0.375 (C=3/8 at pc/eps=1).

## 4. Families scanned
1. CSS-like with polytrope hadronic (Gamma=2,3) + jump + cs2 in {0.3,0.6,1}: 180 EOS (scan_css.py); top entries show stable-node C 0.25-0.30 vs C_TOV 0.10-0.20 (grid-end nodes, not refined).
2. Linear-linear two-segment (eps=e0+p/c1, jump J, slope c2): 160 EOS (scan_lin.py): 17 with global max on hadronic branch and stable-third-family C > C_TOV.
3. Two-parameter family A(pt,D): eps = 1+p (p<pt), 1+D+p (p>=pt), pt in {.05..1}, D in {1..20}: 56 EOS (twin.py, rtol 1e-9): 26 true twins (third-branch M peak < M_TOV, hadronic max at onset); 18 have margin > 0 (pt<=0.5), the 8 with pt=1 do not (hadronic C_TOV already 0.329).
4. Random multi-segment piecewise-constant cs2 (2-5 segments, cs2 log-uniform in [0.03,1] with 30% = 1, breakpoints log-uniform p in [0.02,3] eps0), 1500 continuous (no jump) + 1500 with random jumps: 323 violations of "max stable C = C_TOV" after re-integration over pc up to 1e6 (79 continuous, 244 with jumps); violations on the first branch only (scan_rand.py, verify_rand.py): 0 / 3000.
5. Continuous soft-bump (eps=1+p to pt; cs2 in {0.01..0.1} up to p2; then cs2=1), 180 EOS (cont.py): 44 violations, e.g. pt=0.1, p2=0.4, cs2=0.01: C_TOV=0.1373 (M=0.02432) vs stable third-branch C=0.3155 (M=0.01539). No phase-transition jump needed (still has a sharp kink / near-vertical cs2).
Not done: Read et al. piecewise polytropes with realistic crust and sound-speed-bump (Tews) EOS with pQCD matching; the twin construction needs cs2 small/jump so is what scans 2-5 cover. No attempt at EOS satisfying pQCD or M>2Msun (units are arbitrary: scale-free).

## 5. Best (cleanest) counterexample: EOS A, rational parameters
eps(p) = 1 + p        for 0 <= p < 1/5
eps(p) = 5 + p        for p >= 1/5     (jump Delta eps = 4 at p_t = 1/5, then cs^2 = 1 on both sides)
p continuous non-decreasing, p>=0, causal (dp/deps<=1), eps0=1 surface density (self-bound-like; one can scale eps0 away).

| star | pc (eps0) | M (eps0^-1/2) | R (eps0^-1/2) | C = M/R | stable? |
|---|---|---|---|---|---|
| TOV star (hadronic, pc = p_t^-, no core) | 0.2^- | 0.0426897660 | 0.2116925572 | 0.2016592673 | M-max of the whole sequence (global) |
| candidate, pc=3 (15 p_t) | 3 | 0.0353149172 | 0.1378428041 | 0.256197 | dM/dpc = +2.2e-3 > 0 |
| candidate, pc=2 | 2 | 0.0324902599 | 0.1438834445 | 0.225810 | dM/dpc = +3.5e-3 |
| candidate, pc=5 | 5 | 0.0379496253 | 0.1315633654 | 0.288451 | dM/dpc = +7.3e-4 |
| third-branch M-peak (best stable) | 9.0875 (45.44 p_t) | 0.0389992556 | 0.1244746371 | 0.3133109 | dM/dpc = 0 (edge) |
Third family M < M_TOV (0.0390 < 0.0427), so TOV stays the global max; M(pc) has its minimum at pc = 4.70 p_t ~ 0.94 (dM/dpc>0 for pc between 0.94 and 9.09). Max C over stable stars = 0.31271 (grid) / 0.313311 (peak) vs C_TOV = 0.201659: margin 0.1117 at the M-peak, 0.0545 at pc=3 (easiest to certify: a ranged claim "star with pc=3 has C>0.25 > C_TOV<0.21"). Unstable stars beyond reach C=0.327 at pc=25.4 (irrelevant).
Convergence: rtol 1e-10 vs 1e-13 DOP853: M3 equal to 1e-10, C3 to 1e-8 (surface-event atol); star vs star2 (p-variable, DOP853 and Radau) agree in M to 1e-13 and R to 1e-13 at the sampled pcs.
Bigger margin: pt=1/10, D=20 (eps = 1+p below 1/10, 21+p above): C_TOV=0.13449 vs third-branch peak C=0.32671 (pc=42.3, M3=0.01861 < M_TOV=0.02365), margin 0.192. (From twin.py scan at rtol 1e-9.)

## 6. Conclusion
Under any reading that includes a stable third family (twin stars), the conjecture C_max = C_TOV is false, with margins up to ~0.19 in C, even with strictly causal EOS, with one jump and two rational parameters; continuous EOS with a soft bump do the same. Under the single-branch-to-first-maximum reading, 0 violations were found in 3180 EOS. The paper's evidence is silent on twins; its Eq. (8) assumes single-valued R(M). A faithful certification target: "for EOS A there is a stable star (pc=3) with C > C of the pc=1/5 star, which is the global max-M star".

Scripts: tov.py (solvers), sanity.py, scan_css.py, scan_lin.py, twin.py, one.py, converge.py, scan_rand.py, verify_rand.py, cont.py.

## 7. Dynamical stability of the counterexample: fundamental radial mode (added after the static check)

Numerical exploration, not a proof. The static test dM/dp_c > 0 is not sufficient across a density jump, so omega_0^2 was computed directly (radial.py, run_radial.py, run_radial_A.py in scripts/max_mass/).

Equations (Chandrasekhar 1964; Gondek, Haensel & Zdunik 1997 form, G=c=1, from memory, verified by the checks below): xi = Delta r / r, Dp = Lagrangian pressure perturbation, p' = -(eps+p) g, g = (m+4 pi r^3 p)/(r(r-2m)), e^lambda = 1/(1-2m/r), Gamma p = (eps+p) c_s^2.
- dxi/dr = -(3 xi + Dp/((eps+p) c_s^2))/r + g xi
- dDp/dr = xi [ w2 e^(lambda-nu) (eps+p) r - 4 p' - 8 pi e^lambda (eps+p) p r + r p'^2/(eps+p) ] + Dp [ -g - 4 pi (eps+p) r e^lambda ]
- centre: xi=1, Dp = -3 (eps+p) c_s^2; surface: Dp = 0 (imposed at p = 1e-9 p_c, error O(1e-9)); nu normalised so e^nu = 1-2M/R at the surface. omega_0^2 is the lowest root of Dp(R; w2) (scan then brentq). Unit: eps0 = 1.

Junctions at the interface (my derivation; not checked against the paper's text, which I could not fetch):
- slow conversion (fluid elements keep their phase, interface follows the fluid): xi and Dp continuous.
- rapid conversion (interface stays at p = p_t, baryon flux through it conserved, enthalpy continuous): Dp continuous, and the displacement zeta = xi r jumps by Delta zeta = (Dp/g) [1/(eps_dense+p_t) - 1/(eps_light+p_t)] going outward (dense = inner side). This follows from Dp_side = p'_side (zeta_side - delta_interface) on each side plus (eps+p)(zeta - delta) equal on both sides. Note: it is the displacement that jumps, not "Delta xi continuous". I recall Pereira, Flores & Lugones (2018, ApJ 860, 12) giving the same two cases, but I did not re-read their exact conditions.
- Caveat: a first attempt with a missing 1/r in the rapid junction gave positive omega^2 where dM/dp_c < 0. The validation tests below caught it and it is fixed.

Validation 1, single phase p = eps - 1 (V_out.txt): omega_0^2 = 5.388, 0.668, 0.0770, **-6.9e-6**, -0.0796, -0.631, -1.797 at p_c = 1.0, 1.8, 2.0, **2.0291**, 2.06, 2.3, 3.0. It crosses zero at the mass maximum p_c = 2.02910 (slope about -2.6 per unit p_c, so the 6.9e-6 is a 3e-6 offset in p_c).
Validation 2, EOS A rapid conversion crosses zero exactly where the static criterion says: at the M minimum (p_c about 0.94: omega^2 -0.549 at 0.9, +0.275 at 1.0) and at the third-branch M maximum (p_c = 9.0875: -1.7e-5 / +2.9e-5 at the two resolutions, i.e. zero to numerical noise). So in the rapid case the dynamical and static criteria coincide on the third branch.

EOS A, omega_0^2 (eps0 units), two resolutions (rtol 1e-10, r0 1e-4 | rtol 1e-12, r0 1e-5); the two agree to about 1e-6 relative except near zero:

| p_c | M | R | slow omega_0^2 | rapid omega_0^2 | dM/dp_c |
|---|---|---|---|---|---|
| 0.2001 (just above onset) | 0.0426855 | 0.211686 | +63.4424 / +63.4424 | -3.8802 / -3.8802 | < 0 |
| 0.5 | 0.0328659 | 0.186823 | +107.977 / +107.977 | -3.2042 / -3.2042 | < 0 |
| 0.9 | 0.0292693 | 0.164342 | +156.683 / +156.683 | -0.5493 / -0.5493 | < 0 |
| 1.0 | 0.0292345 | 0.160762 | +161.288 / +161.288 | +0.27547 / +0.27546 | > 0 |
| 2 | 0.0324903 | 0.143883 | +104.411 / +104.411 | +8.0379 / +8.0379 | > 0 |
| **3** | 0.0353149 | 0.137843 | **+60.813 / +60.813** | **+12.312 / +12.312** | > 0 |
| **5** | 0.0379496 | 0.131563 | **+25.884 / +25.884** | **+11.455 / +11.455** | > 0 |
| **9** | 0.0389990 | 0.124590 | **+3.4350 / +3.4351** | **+0.2050 / +0.2051** | > 0 (tiny) |
| 9.0875 (M peak) | 0.0389993 | 0.124475 | +3.1612 / +3.1612 | -1.7e-5 / +2.9e-5 (zero) | 0 |
| 10 | 0.0389755 | 0.123334 | +0.5696 / +0.5697 | -2.0021 / -2.0020 | < 0 |
| 12 | 0.0388072 | 0.121167 | -3.8590 / -3.8589 | -5.6516 / -5.6516 | < 0 |

Conclusions:
- The candidate stars p_c = 3, 5 and 9 have omega_0^2 > 0 under BOTH junctions; the margin is large at 3 and 5 (rapid 12.3 and 11.5), small at 9 (rapid 0.205, because 9 is close to the M peak). So the counterexample star at p_c = 3 (C = 0.256197 > C_TOV = 0.201659) is dynamically stable by the fundamental radial mode. Only the fundamental mode was checked, which is the one that controls loss of stability for a barotropic star.
- Rapid conversion: stable branches are exactly dM/dp_c > 0 here (hadronic up to onset; third branch p_c in (0.94, 9.0875)). The near-onset hybrids with a small core are unstable (omega^2 < 0), as expected for Delta eps = 4 > eps_t/2 + 3 p_t/2 = 0.9.
- Slow conversion: omega_0^2 stays positive well past dM/dp_c = 0 (through p_c = 10, root near p_c about 10.3), and near-onset hybrids are stable. So slow conversion enlarges the stable set (it only adds stars; max stable C can only rise: unstable stars up to p_c = 25.4 reach C = 0.327, but those are beyond omega^2 = 0 under either criterion).
- Caveat: the 1/r bug above shows these junction conditions are mine; the rapid result is self-validated (zero crossings at both dM/dp_c = 0 points), the slow one is not independently validated beyond being the continuous matching.
