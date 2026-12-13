# Lehmer’s Mahler measure problem

This is the home for ongoing work on Lehmer’s conjecture. The question is whether the Mahler measure of a nontorsion algebraic unit is bounded away from one by an absolute constant. The conjecture remains open.

## Current work

The present approach counts sums of distinct powers in the cyclic group of prime order. At width $n=\lceil\log_2 p\rceil$, choose a multiplier of order at least $n$ and retain a set of exponent positions. For a prescribed $t=t(n)$ tending to infinity with $t=o(n)$, ask how many of those positions one can keep while all sums of exactly $t$ powers are distinct.

* A positive fraction of positions, uniformly over the eligible multipliers outside a density-zero set of primes, would give the Mahler gap. The criterion also allows up to $K^t$ representations per sum for an absolute constant $K$. [One-cardinality criterion and its quantifiers](notes/2026-12-13/testing-ordinary-subset-sums-at-one-arbitrarily-slowly-growing-cardinality.md)
* For the powers of **every nontorsion algebraic unit**, at every width, one can retain at least $n/(1+256t^2\ln(2t))$ positions on which all $t$-element subsets have distinct sums. This fraction tends to zero with $t$. The desired uniform positive fraction for growing $t$ remains open. [Periodic masks and the proof of the bound](notes/2026-12-13/periodic-masks-of-polynomial-density-with-no-short-signed-relations.md)
* If the algebraic number has a positive real conjugate $\beta>1$, each sum of $t$ distinct powers has at most $(\beta/(\beta-1))^{t-1}$ representations, for **any** finite set of exponent positions. The bound also transfers to the original prime-field width at reductions of a fixed unit of Mahler measure below two. Its dependence on $\beta$ matters when $\beta$ approaches one. [Largest-fiber bound and the size-biased counting identity](notes/2026-12-13/positive-real-conjugates-bound-the-largest-ordinary-subset-fiber.md)

The [December 13 working notes](notes/2026-12-13/) contain the latest developments. The [research index](research/lehmer-mahler-measure/README.md) covers the earlier algebraic, geometric, dynamical and finite-group approaches. The [dated notebooks](notes/) retain earlier versions and their verification programs. The [recovered experiments](legacy-scratch/) include early manuscripts, numerical witnesses and their source files.

## Reproducing two finite calculations

Run these commands from the repository root with Python 3.

```sh
python3 notes/2026-12-13/verify_minimal_five_term_patterns_at_lehmers_unit.py
python3 notes/2026-12-13/verify_arbitrary_target_transfer_margin.py
```

The first checks the six normalized five-term signed patterns in the stated enumeration at Lehmer’s degree-ten unit. The second checks 32 six-term patterns, a rational margin for the stated lower bound, and a sieve threshold. Each program reports the calculation it verified.

## Origins

The project began in [issue 359](https://github.com/1337isnot1337/solved-conjectures/issues/359). The published research was imported with its path-specific Git history, alongside the dated working copies. Where an older working copy and a published manuscript share a filename, both revisions are available in the history. The [consolidated source repository](https://github.com/sashakolpakov/solved-conjectures/tree/11eacf88030a05370417dbb51e9bcbf54c8eaa4e/research-workspace/research/lehmer-mahler-measure) records the original branches. Imported material carries its [original MIT copyright notice](LICENSE.research).
