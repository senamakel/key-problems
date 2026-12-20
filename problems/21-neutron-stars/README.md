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
| 2 | Prove that no causal matter is more compact: reduce to an optimal-control problem and leave a finite residue for the computer | research |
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

The maximally compact matter p = ε − ε₀ gives C = 0.35404 at its maximum mass in this scan. That is
8 × 10⁻⁴ below the 0.3543 usually quoted. Step 1 settles which is right.
