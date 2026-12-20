"""Find the boxes of central pressure that the programs prove things about. NOT a proof.

The programs in `../programs/` prove a claim, such as "the mass is below L0", for every star with
a central pressure in a box. A box that is too wide fails: the tube around the motions grows
until the checker loses track of it. This script finds boxes that work, by halving the ones that
fail. It writes a one-theorem Totum program for each box, runs `totum` on it, and splits the
boxes that it refuses. What it finds is only a list of numbers: the programs do the proving, and
check each box again. A box that this script gets wrong loses a proof, and cannot make one.

    uv run python scripts/find_boxes.py 0.05 40 '_m < exact("0.30177094184")' --jobs 16

Each program it writes starts from the same series as `causal_maximum_mass`.
"""

import argparse
import itertools
import re
import subprocess
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path

PROGRAMS = Path(__file__).resolve().parent.parent / "programs"


def preamble() -> str:
    """The unknowns, rates and start of `causal_maximum_mass`, up to its first theorem."""
    text = (PROGRAMS / "causal_maximum_mass.totum.py").read_text()
    return text[text.index("_r = unknown") : text.index("@theorem")]


def program(low: str, high: str, claim: str, k: int = 1) -> str:
    """A program with one theorem: every star with central pressure in the box meets `claim`."""
    return f'''{preamble()}
@theorem
def box():
    """One box."""
    pa, pb = exact("{low}"), exact("{high}")
    lp, hp, lm, hm = _start_errors(pb, {k})
    with given(_r > 0, _r - 2 * _m > 0, _pc >= pa, _pc <= pb, _ep >= lp, _ep <= hp, _em >= lm, _em <= hm):
        return reaches(_tov({k}), start=_centre_start({k}), goal=[_p == 0, {claim}], within=3, digits=12, bends=3)
'''


def works(low: str, high: str, claim: str) -> bool:
    """Whether `totum` proves the claim for the box."""
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "box.totum.py"
        path.write_text(program(low, high, claim))
        done = subprocess.run(
            ["uv", "run", "totum", str(path)], capture_output=True, text=True, check=False
        )
    return done.returncode == 0 and not re.search(r"error", done.stderr)


def halve(low: str, high: str) -> str | None:
    """The middle of a box, if it is a short decimal."""
    middle = (Fraction(low) + Fraction(high)) / 2
    text = str(float(middle))
    return text if Fraction(text) == middle else None


def main() -> None:
    """Print the boxes of 0.05 to 40 (or the range given) on which the claim is proved."""
    parser = argparse.ArgumentParser()
    parser.add_argument("low")
    parser.add_argument("high")
    parser.add_argument("claim")
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()
    found: list[tuple[str, str]] = []
    lock = threading.Lock()

    def search(low: str, high: str, depth: int = 0) -> None:
        if works(low, high, args.claim):
            with lock:
                found.append((low, high))
            return
        middle = halve(low, high)
        if middle is None or depth > 12:
            raise SystemExit(f"cannot split ({low}, {high}) further")
        search(low, middle, depth + 1)
        search(middle, high, depth + 1)

    with ThreadPoolExecutor(args.jobs) as pool:
        # Start from eight pieces, so that the jobs begin together.
        edges = [
            Fraction(args.low) + (Fraction(args.high) - Fraction(args.low)) * i / 8
            for i in range(9)
        ]
        names = [str(float(e)) for e in edges]
        list(pool.map(lambda pair: search(*pair), itertools.pairwise(names)))
    for low, high in sorted(found, key=lambda box: Fraction(box[0])):
        print(f'("{low}", "{high}"),')


if __name__ == "__main__":
    main()
