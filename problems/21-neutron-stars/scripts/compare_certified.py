"""Compare the certified intervals of `../programs/` with floats. NOT a proof.

A float that falls outside a certified interval would mean a mistake in the program or here. It
prints each interval, the float, and whether it is inside. Run:

    uv run --group explore python scripts/compare_certified.py
"""

from causal_star import star, star_with_jump

# (what, equation of state, central pressure, quantity, low, high). The equation of state is
# `star` for p = e - 1 and `star_with_jump` for the one with a jump. Quantity 0 is C, 1 the mass.
CERTIFIED = [
    ("max-mass star, C", star, 2.0291, 0, 0.35404, 0.35405),
    ("max-mass star, M", star, 2.0291, 1, 0.30177094184, 0.30177094192),
    ("peak of C", star, 5.21, 0, 0.36376045, 0.36376046),
    ("third family, C at 3", star_with_jump, 3.0, 0, 0.2558, 0.2566),
    ("third family, M at 3", star_with_jump, 3.0, 1, 0.1251, 0.1253),
    ("star at the jump, C", star_with_jump, 0.2, 0, 0.1991, 0.2017),
    ("star at the jump, M", star_with_jump, 0.2, 1, 0.1486, 0.1514),
]

if __name__ == "__main__":
    for what, eos, pc, which, low, high in CERTIFIED:
        value = eos(pc)[which]
        print(f"{what:24s} {low} < {value:.12f} < {high}: {low < value < high}")
    # The mass rises through 3 (the certified boxes are 2.95 to 2.98 and 3.02 to 3.05).
    print(
        "M(2.98) < 0.12506 < 0.12532 < M(3.02):", star_with_jump(2.98)[1], star_with_jump(3.02)[1]
    )
    print("C(5.21):", star(5.21)[0])
