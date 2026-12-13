# Lehmer’s Mahler measure problem

This is the home for ongoing work on Lehmer’s conjecture. The question is whether the Mahler measure of a nontorsion algebraic unit is bounded away from one by an absolute constant. The conjecture remains open.

## Current work

In the additive cyclic group of prime order $p$, put $n=\lceil\log_2 p\rceil$ and $a=\lfloor\log_2 n\rfloor$. For a multiplier $x$ of order at least $n$, choose positions among $1,x,\ldots,x^{a-1}$. Give each nonempty subset $S$ of the retained positions weight $2^{-|S|}$, and add the weights separately for each residue reached by its sum.

* **The open question** is whether one can keep a fixed positive fraction of these $a$ positions while every residue has total weight at most one, for every sufficiently large prime and every eligible multiplier. This would prove Lehmer’s conjecture, and the converse holds. At a given prime the exact worst fraction can be computed in deterministic time polynomial in $\log p$. [Every-prime criterion and finite computation](notes/2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)
* On the full logarithmic-width list one can instead test sums of one prescribed size $t\to\infty$, $t=o(n)$, allowing $K^t$ representations per target. Its optimal density has an exact formula. Each fixed algebraic unit admits some finite $K$ that retains at least half the positions at every width. One finite $K$ that works uniformly across all units would give the gap. [Optimal density and the order of the quantifiers](notes/2026-12-13/the-exact-density-of-masks-with-exponentially-bounded-ordinary-subset-fibers.md)
* If exact uniqueness of $t$-element sums is required, a periodic selection for every nontorsion algebraic unit retains at least $n/(1+256t^2\ln(2t))$ positions. At positive real conjugates a separate counting identity bounds the largest multiplicity. The critical multiplicity base at the golden ratio is exactly two. [Periodic masks](notes/2026-12-13/periodic-masks-of-polynomial-density-with-no-short-signed-relations.md) · [Size-biased counting](notes/2026-12-13/positive-real-conjugates-bound-the-largest-ordinary-subset-fiber.md) · [Exact threshold and radical extensions](notes/2026-12-13/when-the-empty-word-has-maximal-mass-in-a-biased-power-sum.md)

The [December 13 working notes](notes/2026-12-13/) contain the latest developments. The [research index](research/lehmer-mahler-measure/README.md) covers the earlier algebraic, geometric, dynamical and finite-group approaches. The [dated notebooks](notes/) retain earlier versions and their verification programs. The [recovered experiments](legacy-scratch/) include early manuscripts, numerical witnesses and their source files.

## Reproducing the finite calculations

To count every eligible multiplier of the 127-bit Mersenne prime by its largest passing mask, run the census from the repository root. The script declares its python-flint dependency for uv.

```sh
uv run notes/2026-12-13/verify_local_weighted_prime_prefix.py 170141183460469231731687303715884105727
```

Two earlier calculations use Python 3 and its standard library.

```sh
python3 notes/2026-12-13/verify_minimal_five_term_patterns_at_lehmers_unit.py
python3 notes/2026-12-13/verify_arbitrary_target_transfer_margin.py
```

The first checks the six normalized five-term signed patterns in the stated enumeration at Lehmer’s degree-ten unit. The second checks 32 six-term patterns, a rational margin for the stated lower bound, and a sieve threshold. Each program reports the calculation it verified.

## Origins

The project began in [issue 359](https://github.com/1337isnot1337/solved-conjectures/issues/359). The published research was imported with its path-specific Git history, alongside the dated working copies. Where an older working copy and a published manuscript share a filename, both revisions are available in the history. The [consolidated source repository](https://github.com/sashakolpakov/solved-conjectures/tree/11eacf88030a05370417dbb51e9bcbf54c8eaa4e/research-workspace/research/lehmer-mahler-measure) records the original branches. Imported material carries its [original MIT copyright notice](LICENSE.research).
