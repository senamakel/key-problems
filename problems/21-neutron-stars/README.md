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
| 1 | Certify the compactness of the maximally compact star, and its maximum over central pressure | in progress |
| 2 | Prove that no causal matter is more compact: reduce to an optimal-control problem and leave a finite residue for the computer | reduced to a three-variable control problem; the barrier function is still to find ([notes](research/causal-bound-proof.md)) |
| 3 | Search equations of state with phase transitions and twin stars for a counterexample to statement 3, then certify one if found | numerical counterexample found; certification next |

## Results

Nothing is proved yet. What follows is numerical (scipy, two integrators, two tolerances), and is
not a proof. See [the report](research/max-mass-conjecture.md).

**Statement 3 fails if stable twin stars count.** Take ε = 1 + p below p = 1/5 and ε = 5 + p above
it, in units of the surface density: sound at the speed of light on both sides, and one jump of 4
in density. The heaviest star has M = 0.04269, R = 0.21169 and C = 0.2017. A stable star of the
third family, with central pressure 3, has M = 0.03531, R = 0.13784 and C = 0.2562. The third
family's most compact stable star reaches C = 0.3133. The paper never says whether a third family
counts: it describes one branch ending at the maximum mass. Along that first branch, none of 3000
random causal equations of state broke the conjecture.

These stars are stable by their fundamental radial mode too, not only because their mass rises
with central pressure: at central pressure 3, ω₀² = +12.3 when matter converts quickly at the
jump and +60.8 when it converts slowly (units of ε₀; the equations and junction conditions are
written from memory and validated on single-phase stars, where ω₀² crosses zero at the maximum
mass).

**The causal bound is two theorems, and neither is proved.** For the maximally compact matter
p = ε − ε₀, the most compact star of all has C = 0.363760451 at central pressure 5.20997 ε₀, past
the maximum mass and so unstable. The heaviest stable star has C = 0.354042, not the 0.3543
usually quoted. So "every static causal star has C ≤ 0.36376" (theorem A) is a clean target for
a computer-assisted proof, and "every stable one has C ≤ 0.35404" (theorem B) needs a stability
argument besides. Every paper found calls the bound unproved: Urbano & Veermäe (2018), Rezzolla &
Ecker (2025), and Fujisawa et al. (2015), whose proof is local. See
[the notes](research/causal-bound-proof.md).
