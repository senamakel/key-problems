# Causal maximum-compactness theorem: status, proof plan, and what a certifier must check

Scratchpad: `/tmp/claude-1000/s/385503576925/scratchpad/ginz/c/`
(papers as text in `dl/`, all numerics in `num/`). Units G = c = 1 throughout.
Nothing in `/home/ubuntu/work/totum` was edited.

## 0. Headline findings

1. **Nobody has rigorously proved it.** Every source I could read either calls it a
   conjecture, calls the proof "missing", or reaches the number by numerics plus a local
   (necessary-condition) exchange argument. Karageorgis-Stalker do **not** cover the causal
   case. Details in section 2.
2. **The "0.3543" number is not the supremum of the family.** For the family
   `p = eps - eps0` the compactness `M/R` is maximised over central pressure at
   `p_c/eps0 = 5.20997`, with value **0.363760451316** (13 digits stable across three
   integrators). That configuration is on the *unstable* branch, past the mass maximum.
   The value 0.3540 (0.3543 in the literature) is `M/R` at the *maximum-mass* member
   (`p_c/eps0 = 2.0291`). So there are two different theorems:
   * **(A)** over *all* static solutions with causal EOS: `M/R <= 0.363760451...`
     (sharp, attained by the family at `p_c/eps0 = 5.20997`);
   * **(B)** over *radially stable* stars: `M/R <= 0.35404...` (the literature's "causality bound").
   (A) is the clean target. (B) is a much harder, differently-shaped problem (section 5).
3. The causal problem is a **3-state optimal control problem with one-sided control** in
   scale-invariant variables (section 3). That form makes (A) amenable to a verification
   (barrier / value-function) certificate, with a finite list of inequalities (section 4).
   I did not complete such a proof; the exact obstruction is the construction of the
   value-function-like barrier, not any open mathematics I could find.
4. Literature numerics have small errors: Fujisawa et al. 0.3636403 (mine 0.3637605);
   0.3543 vs 1/2.824 = 0.35411 vs my 0.354042 for the max-mass member (section 2.8).

## 1. Statement

**Class.** A static spherically symmetric perfect-fluid star in GR: `eps(r) >= 0`, `p(r) >= 0`,
TOV on `[0,R]`, regular centre, `p(R) = 0`, exterior Schwarzschild, barotropic EOS `p = p(eps)` with
* `p(eps)` non-decreasing, `p >= 0`;
* causal: `0 <= dp/deps <= 1` a.e. Equivalent: `p` non-decreasing and `eps - p` non-decreasing in `eps`
  (i.e. `p(eps)` is 1-Lipschitz and non-decreasing);
* plateaus of `p(eps)` (first-order transitions: `p` constant, `eps` jumps) **are allowed**, so
  `eps(p)` may jump upward in `p`.

**Positive surface density.** Allowed, and it is the generic case: the extremal family has surface density
`eps(R^-) = eps0 > 0` (a density discontinuity to vacuum), equivalently `p(eps) = 0` on `[0,eps0]`.
The bound is scale-free, hence independent of `eps0`. Requiring `eps(R^-) = 0` is permitted
only if one allows the plateau `p = 0` on `[0,eps0]` (then the surface density is still `eps0`
from inside). If one insisted on a continuous, strictly increasing `p(eps)` with `eps_s = 0`,
the supremum would be approached, not attained. The condition that matters is `eps_s >= 0`
(it makes `eps - p >= 0` everywhere, see Lemma 1).

**Theorem A (target).** For every such star, `GM/(R c^2) <= beta_A := max_w beta_stiff(w) = 0.36376045131...`,
where `beta_stiff(w0)` is the compactness of the star `p = eps - eps0` with `eps_c/eps0 = w0`;
the maximum is at `w0 = 6.209970`. The bound is sharp.

**Theorem B (the literature's version).** Among radially stable stars, `M/R <= 0.354042...`
(compactness of the maximum-mass member of the family, `w0 = 3.029097`, `M sqrt(eps0) = 0.0851280110`,
`R sqrt(eps0) = 0.2404457474`). Unproved, and see section 5 for why it is harder.

## 2. Literature status

### 2.1 What is rigorous (but does not cover the causal case)

* **Buchdahl 1959**: `2M/R <= 8/9` for isotropic fluids with `eps` non-increasing outward.
  Rigorous. *Our class is inside it*: Lemma 1 shows causality plus `p` strictly decreasing
  forces `eps` non-increasing in `r`. So every causal star has `M/R <= 4/9`, which gives the
  a-priori bound used in section 3.
* **Andreasson**, arXiv gr-qc/0702137 (journal reference Commun. Math. Phys. 274 (2007) 409, from memory, not checked), abstract: "we remove both of
  these assumptions and consider any static solution of the spherically symmetric Einstein equations for
  which the energy density rho >= 0, and the radial- and tangential pressures p >= 0 and pT, satisfy
  p + 2pT <= Omega rho, Omega > 0, and we show that sup 2m(r)/r <= ((1+2Omega)^2 - 1)/(1+2Omega)^2".
  Pointwise energy-condition input only; no sound speed.
* **Karageorgis-Stalker**, arXiv:0707.3632 (v2, 8 Oct 2007), "Sharp bounds on 2m/r for static spherical
  objects". Abstract: "Sharp bounds are obtained, under a variety of assumptions on the eigenvalues of
  the Einstein tensor, for the ratio of the Hawking mass to the areal radius in static, spherically
  symmetric space-times." Theorem 4.1 assumes non-negative `p_R, p_T, mu` and gives five sharp bounds:
  (1) `p_R + 2p_T <= mu`: `2m/r <= 8/9`; (2) `p_R = p_T`: `<= 12 sqrt2 - 16 ~ 0.9706`;
  (3) `p_R = p_T <= mu`: `<= 0.865`; (4) `p_T <= mu`: `<= (2 sqrt2 + 2)/5`; (5) `p_R, p_T <= mu`: `<= 0.963`.
  **There is no sound-speed or `dp/d eps <= 1` hypothesis, and no EOS hypothesis at all.** All hypotheses are
  *pointwise* in `r`. Their text: "the method employed is quite general and can be used to obtain sharp
  bounds on 2m/r for any matter model, not just those described below." Their method is a phase-plane
  argument in `x = 2m/r`, `y = 8 pi r^2 p_R` with a Lyapunov-type quantity `w_n(x,y)` (their (5.1)-(5.3)).
  A sound-speed bound constrains `p` against `eps` at *different* radii, i.e. it bounds a derivative of
  `eps - p` (second order in `(x,y)`), so it needs one extra state variable (our `D`, section 3).
  It is not in their theorem. **They do not prove the causal bound.**
* **Barraco-Hamity** (PRD 65, 124028, 2002, reference from memory): Buchdahl's assumptions plus dominant energy `p <= eps`
  give `M/R <= 3/8` (as reported in Fujisawa et al.; I did not retrieve the original). Rigorous, but 3/8 = 0.375 > 0.3638.

### 2.2 Koranda-Stergioulas-Friedman 1997 (ApJ 488, 799; astro-ph/9608179)

Their subject is the minimum rotation period and maximum rotating mass, not compactness. Their EOS (1) is
`p = 0 (eps <= eps_C), p = eps - eps_C (eps >= eps_C)`. Abstract: "The minimizing EOS yields models with a
maximally soft exterior supported by a maximally stiff core." The "minimizing EOS" is found by numerical
search over a flexible 2-parameter ansatz (their section 4.3), not by proof. They also write that
Glendenning "missed" the constant-pressure region. No statement about `M/R <= 0.3543` is made or proved
there. (Glendenning 1992 is PRD **46, 4161**, per KSF's reference list, not 1274.)

### 2.3 Lattimer-Prakash

* arXiv:1305.3510 (Sec 2.2): "Koranda et al. (16) suggested that absolute limits to neutron star structure
  could be found by considering a soft low-density EOS coupled with a stiff high-density EOS, which would
  maximize the compactness M/R." Then solve the one-parameter family; "The maximally compact solution has
  the largest value of Y [mass], which occurs when w0 = 3.034, Xc = 0.2404, and Yc = 0.08513" and
  `R >= 2.824 GM/c^2`. **Note:** they maximise the *mass* over `w0`, not `M/R`; and their eq. (7) as printed
  has `4 pi x^3 w` where `4 pi x^3 (w-1)` is required (with `p = eps - eps0`). I checked: the printed form
  gives a different (wrong) star; the corrected form reproduces their numbers up to rounding.
* arXiv:1512.07820 (Phys. Rep. 621, 127), Sec 2.2: "Koranda, Stergioulas & Friedman [42] **conjectured**
  that the most compact configurations are produced when the low-density EOS is very soft ... and the
  high-density EOS is very stiff." Value quoted: "0.3543 = 1/2.823".

### 2.4 Haensel-Zdunik 1989 (Nature 340, 617) and Haensel-Lasota-Zdunik 1999 (astro-ph/9905036)

HLZ: "It is therefore rather natural to expect that in order to maximize z_s under the condition of
causality, one has to maximize the sound velocity throughout the star. Together with condition of density
continuity in the stellar interior this points out at the CL EOS ... introducing density discontinuities does
not increase the value of z_s, see [12]." That is a plausibility argument ("rather natural to expect").
They compute `z_max = 0.8509` and `x_max = 2M/R = 0.7081` (= 0.35405 for M/R, consistent with mine) and
say Lindblom (1984, ApJ 278, 364, a "variational method") overestimated z_max by about 5%
(extrapolated to 0.891). Lindblom 1984 itself I could not retrieve.

### 2.5 Rhoades-Ruffini 1974 (PRL 32, 324)

Not retrieved. From Fujisawa et al. and KSF: they applied optimal control (Pontryagin) to the *maximum mass*
for a fixed low-density matching, giving the stiff-above-matching EOS (3.2 Msun for their matching density;
Hartle-Sabbadini 1977 showed sensitivity to the matching density, `M_max ~ 4.8 (2e14 g/cm^3 / eps_m)^{1/2}`).
The result is for *mass at fixed matching density*, a different functional from `M/R`.
Urbano-Veermae (below) note that stiffest-EOS extremality for fixed central density and pressure
"does not imply maximal compactness".

### 2.6 Fujisawa-Saida-Yoo-Nambu 2015 (CQG; arXiv:1503.01517) -- the closest paper

Abstract: "we further decrease the Barraco-Hamity's bound to B_new ~ 0.3636403 (< 3/8) by adding the
subluminal (slower-than-light) condition of sound speed. In our analysis, we solve numerically
Tolman-Oppenheimer-Volkoff equations, and the mass-to-radius ratio is maximized by variation of mass,
radius and pressure inside the fluid ball as functions of mass density."
Method: optimal control with `sin^2 U = dP/dSigma`; step 1 is a *local* exchange ("parallelogram")
argument in an infinitesimal density interval giving `dP/dSigma in {0,1}`; step 2 reduces to a
one-parameter function `f(P_c)` of the stiff EOS; step 3 maximises `f` numerically (`P_c = 0.8386058`).
They themselves state the gap: "It has not been examined so far whether or not M*/R* for equation of state
(26b) (or (26a)) is maximum (or minimum) even when the values of Pc and Sigma* vary."
Assumptions: barotropic, `eps` non-increasing outward, subluminal. So this **is theorem A** (the unstable
branch is included: they maximise over all `P_c`), but numerically and via necessary conditions only.
Their 0.3636403 is about 1.2e-4 below the true family maximum 0.3637605 (their numerics are approximate; my
value is stable to 1e-13 across DOP853, Radau, LSODA and initial radius). Their `lim_{P_c->1} f = 1/4` also
disagrees with mine (values oscillate and tend to 1/3: 0.33325-0.33336 on `w0 in [1e6,1e9]`).

### 2.7 Other sources

* **Urbano-Veermae**, arXiv:1810.07137, Sec 2.2: "The LinEoS (20) deserves attention as another extremal toy
  model since it produces the most compact stars from all possible EoS satisfying dP/d rho <= omega ...
  **Although a rigorous analytic proof of this statement is missing, it is supported by numerical studies
  which has so far failed to provide counterexamples.** We remark that although it is proved that
  saturating the bound for causality or microscopic stability, 0 <= dP/d rho <= 1, gives the extremal mass for
  a fixed central density and pressure [61 = Rhoades-Ruffini], this does not imply maximal compactness.
  In fact, it is relatively easy to produce counterexamples, e.g. configurations where a LinEoS with a
  smaller omega but gives a more compact star if the central density and pressure are fixed."
  (I confirm that counter-direction numerically: section 4.4.) They quote `C_max = 0.354`.
* **Rezzolla-Ecker**, SciPost Phys. 20, 014 (2026), arXiv:2510.12870: "Haensel and Zdunik [12] have argued
  that the most compact configurations are produced when the low-density part of the EOS is maximally soft,
  while the high-density is maximally stiff ..., thus obtaining a maximum compactness of C = 0.3543 =
  1/2.8294 [13, 14]." On the conjecture `C_max = C_TOV`: "a rigorous analytical proof is lacking, at least
  to the best of our knowledge." **My check contradicts that conjecture as literally stated for the full
  static sequence**: for `p = eps - eps0`, `M/R` keeps rising past the mass maximum (0.3540 -> 0.36376 at
  `w0 = 6.21`). It can only hold for the stable branch. Also their 2.8294 differs from 2.823/2.824.
* **Raposo et al.**, arXiv:2202.00043: "by imposing causality in the fluid limit we recover the so-called
  causal Buchdahl bound [4, 13], C ~< 0.364" and "radial stability ... imposes C ~< 0.354". Citation of
  the numerical results above, not a proof. (Elastic matter: `C ~< 0.462` conjectured causal maximum.)
* **Soliton boson stars / causal Buchdahl bound**, arXiv:2111.03870: uses the LinEoS as "a useful toy model
  for understanding the maximally compact and causal configurations" (cites [111], [113]); no proof.
* Chen-Piekarewicz arXiv:1505.07436 is about inferring the EOS from M-R templates; not relevant.

### 2.8 Verdict, and what is novel

* **Proved anywhere?** No. Karageorgis-Stalker, Andreasson, Barraco-Hamity prove rigorous bounds under
  pointwise energy conditions, none using `dp/d eps <= 1`; the strongest rigorous causal-free bound is 3/8.
* **Heuristic/numerical:** KSF/HZ/LP (soft-then-stiff and the number), Fujisawa et al. (local exchange +
  numerics, for theorem A), Urbano-Veermae ("rigorous proof is missing"), Rezzolla-Ecker ("lacking").
* **So a certified proof of theorem A would be new.** Even a certified weaker bound below 3/8 under
  causality (e.g. `M/R <= 0.37`) would be a new rigorous result.
* **Novel observations from this work** (should be double-checked by Totum): (i) the family maximum over
  `p_c` is 0.363760451316 on the unstable branch and 0.35404 at max mass; (ii) the literature's value 0.3543
  is slightly off (1/2.8245 = 0.35404); (iii) the Rezzolla-Ecker conjecture fails for the unstable branch.

## 3. Reduction to optimal control (rigorous part)

Let `a = m/r`, `P = 4 pi r^2 p`, `D = 4 pi r^2 (eps - p)`, `t = ln r`. Write `delta = eps - p`.

**Lemma 1 (EOS = monotone `delta`).** In a star with `p'(r) < 0` (true while `eps + p > 0` and
`m + 4 pi r^3 p > 0`, which holds from the regular centre), causal non-decreasing `p(eps)` gives: `eps(r)` and
`delta(r)` are non-increasing in `r`. Proof: for `r1 < r2`, `p(r1) > p(r2)` so `eps(r1) > eps(r2)` (p non-decreasing);
and 1-Lipschitz gives `eps(r1) - eps(r2) >= p(r1) - p(r2)`. At the surface `delta(R^-) = eps_s >= 0`, hence `delta >= 0`
everywhere, `D >= 0`. Conversely every non-increasing `delta(r) >= 0` defines an admissible EOS. Jumps of
`delta` are the plateaus (phase transitions). Carathéodory solutions suffice; no impulsive calculus is needed.

**Lemma 2 (a-priori bounds).** (i) Buchdahl (class contained, Lemma 1): `a <= 4/9 < 1/2`
(continuation argument as in Karageorgis-Stalker Remark 4.2 shows no `2m = r` is reached first).
(ii) `P <= 1`: at an interior maximum of `P`, `P' = 0` forces `2P(1-3a-P) = D(a+P) >= 0`, so `P < 1 - 3a <= 1`;
`P(0) = 0`. (iii) `D <= D_max ~ 2.06`: `a' = D + P - a >= D - a`, and `D e^{-2t}` is non-increasing, so
`D(t) >= D(t1) e^{-2(t1-t)}`; integrating `a'` over one unit of `t` with `a <= 4/9` gives
`D(t1)(1-e^{-2})/2 <= 8/9`. So the state lives in the compact box `K = [0,4/9] x [0,1] x [0,D_max]`.

**Scaled system** (derived by hand, verified numerically against the dimensionful TOV: the scaled
integration of the family gives 0.3637604513146962 and 0.35404249985646746, matching to 1e-12):

```
a' = D + P - a
P' = 2P - X,         X = (D + 2P)(a + P) / (1 - 2a)
D' = 2D - c,         c >= 0   (c is the measure -d(delta)/dr * ... ; c = 0 means p = eps - const)
```
with `' = d/d ln r`. The control `c` enters only through `D`, one-sided. `c >= 0` is exactly
"`eps - p` non-increasing outward"; atoms of `c` are density jumps at fixed `p`.
The star ends at the first `t` with `P = 0`; the objective is `a` there. Germ at the centre:
`(a,P,D) -> 0` with `a = (D+P)/3 + O(rho^2)` (linear spectrum: -1 for `a`, +2 for `P`, `D`).
Any central ratio `p_c/eps_c in [0,1]` is a different direction of approach to the origin.

**Why c = 0 should be optimal (Pontryagin).** `H = lam_a (D+P-a) + lam_P (2P - X) + lam_D (2D - c)`, maximise
over `c >= 0`: `c = 0` iff `lam_D >= 0`; `lam_D < 0` gives `c = +infinity` (an impulse, i.e. a density jump);
singular arcs `lam_D = 0`. `lam_D = dV/dD` for the tail value function `V`, and `V` is non-decreasing in `D`
automatically (one may jump down immediately), so `c = 0` except on `V_D = 0` sets. This is what
Fujisawa et al.'s "parallelogram" step encodes. Necessary conditions only; existence of an optimum is not
needed by the verification route below.

**Numerical support for "soft-then-stiff ... in fact just stiff":**
* Differential evolution over EOS with k = 1,2,3,4 density jumps (jump heights/positions free, `p_c` free,
  `eps_s` normalised to 1): all runs converge to 0.3637604513159 with every jump *above* `p_c`
  (`num/optA.py`, files `optA_*.out`). No improving EOS found.
* First variation: add a density jump of size `h` at `p_t < p_c` to the optimum (`p_c/eps0 = 5.20997`):
  `d beta / d h < 0` for all `p_t` (e.g. -0.0026 at `p_t = 0.01`, -0.0320 at 0.5, -0.0001 at 5.0). So the
  switching function has the right sign: `num/switch.py`.
* At other `p_c` the sign can be positive (e.g. `p_c = 100`, `p_t = p_c/2`: +1e-4), consistent with
  Urbano-Veermae: stiffest-at-fixed-`p_c` does not maximise `beta`. Hence the comparison must be with a
  *different* member of the family, not the same `p_c`; this is why a naive pointwise comparison theorem fails.

## 4. Verification certificate (what a computer would check)

**Verification theorem.** Let `Psi: K -> R` be Lipschitz with
* (V1) `Psi(a,0,D) >= a` on `K cap {P = 0}`;
* (V2) `Psi` non-decreasing in `D` (so a downward jump of `D` cannot raise `Psi`);
* (V3) `grad Psi . F0 <= 0` a.e. on `K cap {P > 0}`, with `F0 = (D+P-a, 2P-X, 2D)` the `c = 0` field
  (equivalently `Psi` is non-increasing along every `c = 0` flow);
* (V4) germ: `limsup_{t -> -inf} Psi(x(t)) <= beta_A + eta` for every admissible star.
Then every admissible star has `a(R) <= beta_A + eta`. Proof: `Psi(x(t))` is absolutely continuous plus
downward jumps; `d/dt Psi = grad Psi . F0 - c Psi_D <= 0`; end at `P = 0` with (V1).

Because `V` (the tail value function) satisfies V1-V3 with equality in the HJB sense, a valid `Psi` exists
iff the theorem holds on the reachable set; the work is to produce a certified upper approximation.

**What I tested about candidate `Psi`.**
Let `Phi(a,P,D)` be `a` at `P = 0` along the `c = 0` flow from `(a,P,D)` (the "stiff completion").
* `Phi` is flow-invariant, so V3 holds with equality; but **`Phi_D < 0` on part of the box** (1278 of 4000
  random states: e.g. `(a,P,D) = (0.29, 0.012, 0.0015)`), so `Phi` alone violates V2. These states are
  above the stiff surface, reachable only by downward jumps. Fix: `Psi = Vtilde(a,P,D) := sup_{D' <= D} Phi(a,P,D')`
  (the value after one optimal immediate jump); V2 holds by construction.
* On *arbitrary* box states `Vtilde` is **not** a supersolution (282 of 788 tests: later jumps help).
  On *reachable* states (random controlled stars from the centre, 334 tests, `num/reach2.py`) the worst
  increase of `Vtilde` along `c = 0` flow is 1.5e-5, within the `D'` grid resolution (30 points), i.e. no
  violation beyond discretisation error. And the maximum of `Vtilde` over reachable samples is 0.3637595 <= beta_A.
  So the supersolution property seems true **only on the reachable set**, which means the certificate
  needs an *invariant region* `Omega` containing every reachable state (see C6).

**Finite list of inequalities** (all in interval arithmetic on a mesh of `K`, adaptive near the optimal
orbit, where the inequalities are tight):
* **C0 (constants).** Rigorous enclosure `beta_A in [0.3637604, 0.3637605]`: interval ODE enclosure of the
  one-parameter family (flow from the germ series at `w0 in [6.2099, 6.2100]`, with the centre expansion
  `p = p_c - (2 pi/3)(eps_c+p_c)(eps_c+3p_c) r^2 + O(r^4)` carrying a Lagrange remainder, then the sign of
  `beta'(w0)` or a branch-and-bound upper bound of `beta_stiff(w0)` over `w0 in [1, W]`). This gives the
  *lower* bound (sharpness) and the number used in V4.
* **C1 (terminal).** For every mesh cell `B` meeting `P = 0`: `inf_B Psi >= sup_B a`.
* **C2 (D-monotone).** For every cell, `Psi(v + dD) >= Psi(v)` along `D`-edges (exact for multilinear `Psi`).
* **C3 (flow).** For every cell in `Omega cap {P > 0}`: interval enclosure of `grad Psi . F0` has upper end `<= 0`
  (`F0` enclosed with `1 - 2a >= 1/9`, since `a <= 4/9`; denominators are safe).
* **C4 (germ).** For `rho = D + P <= rho0` and the cone `|a - (D+P)/3| <= kappa rho^2` (an explicit trapping
  region at the origin, proved from the linearisation: eigenvalues `-1, 2, 2`): `Psi <= beta_A + eta`,
  uniformly in the direction `D/P in [0, inf]`. The `D/P -> 0` end (`p_c -> inf`, `p = eps` limit) is covered
  the same way; there the orbit passes the saddle `(a,P,D) = (1/4,1/4,0)` (singular solution of `p = eps`),
  and `beta_stiff -> ~1/3` (0.3332-0.3342 for `w0 > 1e3`). So **no separate tail argument in `w0` is needed**:
  `Psi` handles all central pressures at once.
* **C5 (bounds on `K`).** Lemma 2 (i)-(iii). (i) is Buchdahl's theorem (cite); (ii),(iii) are two-line proofs.
* **C6 (invariant region).** `Omega = {x in K: a >= g(P,D)}` with `g` a lower barrier (`g` non-decreasing in `D`,
  `grad(a-g).F0 >= 0` on the boundary, `(0,0,0)`-germ inside). Candidate: `g = G0`, the unstable
  manifold of the origin under the `c = 0` flow (the surface swept by all stiff stars). Needs a 2D flow
  enclosure; if skipped, C3 must hold on all of `K` and `Psi` must then be the true HJB value function.

**Staged milestones that need less than the sharp theorem:**
1. Certified `beta_stiff(w0) <= 0.3638` for all `w0` plus a certified lower bound 0.36376 (the family max).
   Pure ODE enclosure; this alone certifies "the family's supremum", which is already what the question
   literally asks for in the one-parameter sense.
2. A *coarse* `Psi` (e.g. 0.38) is easy and gives a rigorous causal bound; with `Psi` accurate to 0.37 it
   beats Barraco-Hamity's 3/8 under (weaker) assumption causality + Buchdahl.
3. Sharp theorem A: refine along the optimal orbit; tightness is a 1D curve in 3D, so adaptive meshing is
   essential; slack `eta` unavoidable (final statement `<= 0.363761`).

## 5. Why theorem B (stable stars, 0.3543) is not this problem

* "Stable" is a *global* property of the EOS, not of one star: first extremum of `M(p_c)` along the
  sequence, or radial eigenvalues `omega^2 > 0` (Chandrasekhar). It adds a linearised (variational) state
  `(dm/dp_c, dr/dp_c)` and a Sturm-Liouville condition, i.e. a 5-7 dimensional problem with an
  equality constraint at `M_TOV` (`dM/dp_c = 0`) or an eigenvalue sign condition.
* The naive criterion `dM/dp_c > 0` is **wrong in presence of density jumps** and I hit that trap:
  an EOS `p = eps - eps0` below `p_t = 5.134` with a very large density jump above gives a `M(p_c)` curve
  with a "rising" segment at `beta = 0.363758` (`num/scanB3.py`, top rows). That star is the unstable
  pure star with a negligible dense core; the fundamental mode is still unstable (mode counting: first
  maximum adds one unstable mode, the transition kink adds another, the later minimum removes only one).
  A correct statement of B must use mode counting or the eigenvalue problem.
* Also ill-conditioned: `M(p_c)` is flat to ~1e-7 near its peak, so `beta` at the peak is first-order
  sensitive to peak location. My DE over jump-EOS with a crude peak detector produced a spurious 0.3545
  (just past the true peak 2.029, `beta` there is still increasing). With a corrected tolerance and
  first-maximum detection, a 432-EOS grid of single-jump EOS (`p_t in [0.02,20]`, `h in [0.05,3000]`)
  never beat 0.354042 (`num/scanB.py`). That is weak evidence, not a proof.
* So B is the real research-grade statement; A is what interval methods can finish. I recommend
  stating both, certifying A, and giving B as a clearly labelled conjecture with the mode-counting issue.

## 6. Computer-checkable residue (summary for Totum)

Totum would need to certify, for the system `S` in section 3 on `K`:
1. A rigorous enclosure of the stiff family maximum `beta_A = 0.363760451316 (+- 1e-9)` at `w0 = 6.20997`
   (interval flow of `S` with `c = 0` from the centre series; derivative sign or branch-and-bound).
2. A barrier `Psi` (piecewise multilinear on an adaptive mesh) with C1-C4 (and C6 for the reachable region),
   all as interval inequalities of the vector field `F0` over cells; plus the germ lemma C4 at the origin
   (trapping cone with explicit remainder) and the saddle-neighbourhood estimate at `(1/4,1/4,0)`.
3. The monotone structure `Psi_D >= 0` (C2) and `Psi >= a` at `P = 0` (C1).
The existing Totum pieces that fit: interval flows from an exact start in boxes (`flows.py`, `orbits.py`),
the independent checker (`certificates.py`), `root_between` for the stationarity of `beta_stiff` at `w0`.
New: a verification-style rule "function non-increasing along every admissible control" (a Lyapunov /
barrier rule with one-sided control), which is not a current Totum proof shape.

## 7. Risks

1. **V3 may fail on part of the reachable set** if later density jumps help somewhere the sampling missed.
   Then `Psi` must be the full 3D HJB value function (semi-Lagrangian solve + certify), more expensive.
   Evidence against it: DE with up to 4 jumps, first-variation signs, 334 reachable-state tests.
2. **Tightness**: `beta_A` is attained, so every inequality is tight along the optimal stiff orbit; the
   mesh must be adaptive along a 1D curve in 3D; need `eta > 0`. The theorem will read `<= 0.36377`, not `= 0.363760451...`.
3. **The origin is singular** (eigenvalue pattern `-1, 2, 2`, directions `D/P in [0,inf]`); C4 requires
   a rigorous trapping region with explicit constants, including the `p_c -> inf` end (saddle at `(1/4,1/4,0)`).
4. **Class definition**: allowing atoms of `c` (phase transitions) and positive surface density must be in the
   statement; excluding either changes which theorem is true only in whether the supremum is attained.
5. **Stability**: do not state the 0.3543 bound as a consequence of theorem A. It is a different, harder theorem.
6. **Rounding in the literature**: do not quote 0.3543 or 2.823 as exact; the family's max-mass compactness
   computes to 0.354042 (1/2.82446). `M_max sqrt(eps0) = 0.0851280110` vs LP's 0.08522, `w0 = 3.0291` vs 3.034.
   Fujisawa's 0.3636403 and `P_c = 0.8386` are likewise low-precision (true 0.3637605, `P_c = 0.83897`).
7. I did not fetch Rhoades-Ruffini, Lindblom 1984, Haensel-Zdunik 1989, Barraco-Hamity or Hartle 1978.
   The claims about them rest on the citing papers named above.

## 8. Reproducibility

Everything is in `num/`: `gen.py` (TOV with piecewise-constant `delta(p)`, exact jump handling),
`fam2.py` (family maximum and max-mass), `chk.py` (integrator cross-check), `lpcheck.py` (Lattimer-Prakash
eq. (7) as printed vs corrected), `optA.py` (DE over jump EOS), `switch.py` (first variation),
`phi.py`/`vtil.py`/`reach.py`/`reach2.py` (stiff completion `Phi`, `Vtilde`, reachable-set tests),
`scanB.py`/`scanB3.py` (stable-branch scans). Literature texts: `dl/*.txt`.
