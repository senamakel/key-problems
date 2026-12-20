# Key problems

In 1971 Vitaly Ginzburg listed the problems of physics and astrophysics he thought most important
and most interesting, and he kept the list up to date for the rest of his life (*Key Problems of
Physics and Astrophysics*, Mir, 1978; *Physics-Uspekhi* 42, 353, 1999). This repository works on
the ones that are still open and that a computer can settle, with
[Totum](https://github.com/tinyhumansai/totum): every claim here is a theorem that Totum proves
and checks again with its certificate checker, which uses no floating point.

## Problems

| § | Problem | What we try to settle | Status |
| --- | --- | --- | --- |
| 21 | [Neutron stars](https://github.com/senamakel/key-problems/tree/main/problems/21-neutron-stars) | How compact can a causal star be? Is the heaviest star always the most compact? | in progress |

## Layout

```text
problems/<§>-<name>/
├── README.md     # the question, what is known, what we proved, what is still open
├── programs/     # *.totum.py: the proofs, checked in CI
├── research/     # literature notes and reports, with sources
└── scripts/      # numerical exploration; nothing here enters a proof
```

## Check it

```sh
uv sync
uv run totum --no-sorry problems
```

The scripts need the `explore` group: `uv sync --group explore`.

## Rules

The rules are Totum's own: exact numbers or proved error bounds, no float in a claim, every
measured number with its source, nothing unfinished (`sorry`) in `programs/`, and never a
claim weakened until it passes. A capability that the proofs need and that any law could use
goes to Totum itself, as a pull request there, not here.

## License

GPL-3.0-only, as Totum.
