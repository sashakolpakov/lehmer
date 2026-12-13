# Lehmer’s Mahler measure problem

This is the home for ongoing work on Lehmer’s conjecture. The question is whether the Mahler measure of a nontorsion algebraic unit is bounded away from one by an absolute constant. The conjecture remains open.

## Current work

In the additive cyclic group of prime order $p$, put $n=\lceil\log_2 p\rceil$ and $a=\lfloor\log_2 n\rfloor$. For a multiplier $x$ of order at least $n$, choose positions among $1,x,\ldots,x^{a-1}$. Give each nonempty subset $S$ of the retained positions weight $2^{-|S|}$, and add the weights separately for each residue reached by its sum.

* **The open question** is whether one can keep a fixed positive fraction of these $a$ positions while every residue has total weight at most one, for every sufficiently large prime and every eligible multiplier. This would prove Lehmer’s conjecture, and the converse holds. Inside every passing mask of size $m$ one can retain more than $0.1402765m$ positions with all subset sums distinct. At a given prime the exact worst fraction can be computed in deterministic time polynomial in $\log p$. [Every-prime criterion and finite computation](notes/2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md) · [Counting the dissociated subsets of a passing mask](notes/2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md)
* For a fixed width $a$ and size cutoff $k$, one integer polynomial $G_{a,k}$ records every eligible multiplier with best mask size at most $k$ at every sufficiently large prime on this schedule, for $k\le\delta a$ and fixed $\delta<1/12$. It suffices to show that for some fixed positive $\delta$ the degree of $G_{a,\lfloor\delta a\rfloor}$ is $o(a^2)$ along an unbounded sequence of widths. It also suffices to bound the number of eligible multipliers of rank at most $\delta a$ by an absolute constant at every sufficiently large prime. One unusually low rank forces quadratically many distinct exceptions at that same prime as the ratio of the cutoff to the rank grows. [Catalogue polynomial and degree criterion](notes/2026-12-13/the-polynomial-of-all-failing-weighted-power-masks.md) · [Same-prime counting theorem](notes/2026-12-13/how-one-small-weighted-mask-rank-propagates-at-the-same-prime.md) · [Test at one primitive binary-field root](notes/2026-12-13/testing-all-weighted-mask-failures-at-one-root-in-characteristic-two.md) · [Exceptions outside a group of bounded multiplicative rank](notes/2026-12-13/counting-failing-weighted-multipliers-in-a-fixed-multiplicative-group.md)
* If the order $r$ satisfies $\varphi(r)\le Cn$, one can keep a positive fraction with every subset sum distinct. At the degree-ten benchmark and its full-degree radicals with $a>10h$, where $h$ is the radical index, a periodic selection retains $\lceil19a/48\rceil$ positions. Its asymptotic upper bound is $0.400424a+o(a)$. [Order bound](notes/2026-12-13/totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md) · [Periodic selection and integer certificate](notes/2026-12-13/a-periodic-weighted-subset-of-the-degree-ten-power-list.md)
* At any prime the entire first $m$ positions pass outside $O(2^{18m/25})$ multipliers. This includes $m=\lceil\log_2 p\rceil$, where the exceptional count is $O(p^{18/25})$. At all other multipliers the maximum nonempty weight is at most $1/2+m2^{-m/1500}$ for sufficiently large $m$. A failure of the uniform conjecture would also force linearly many distinct first failure lengths on a positive fraction of primes in each sufficiently large dyadic interval. [Recursive incidence bound and certificate](notes/2026-12-13/recursive-counting-of-fixed-size-subset-sum-fibers.md) · [First failure lengths](notes/2026-12-13/the-first-weighted-prefix-failure-at-power-preimages.md)
* On the full logarithmic-width list one can instead test sums of one prescribed size $t\to\infty$, $t=o(n)$, allowing $K^t$ representations per target. Its optimal density has an exact formula. Each fixed algebraic unit admits some finite $K$ that retains at least half the positions at every width. One finite $K$ that works uniformly across all units would give the gap. [Optimal density and the order of the quantifiers](notes/2026-12-13/the-exact-density-of-masks-with-exponentially-bounded-ordinary-subset-fibers.md)
* If exact uniqueness of $t$-element sums is required, a periodic selection for every nontorsion algebraic unit retains at least $n/(1+256t^2\ln(2t))$ positions. At positive real conjugates a separate counting identity bounds the largest multiplicity. The critical multiplicity base at the golden ratio is exactly two. [Periodic masks](notes/2026-12-13/periodic-masks-of-polynomial-density-with-no-short-signed-relations.md) · [Size-biased counting](notes/2026-12-13/positive-real-conjugates-bound-the-largest-ordinary-subset-fiber.md) · [Exact threshold and radical extensions](notes/2026-12-13/when-the-empty-word-has-maximal-mass-in-a-biased-power-sum.md)

Two results describe where the worst fraction can occur. The exact minimum at a given short width is attained by a prime-field multiplier in **every sufficiently large dyadic interval of primes**. For a source with small total logarithmic expansion $H$ concentrated in finitely many conjugates, the limiting density in the dyadic test is asymptotic to $H/\ln(3/2)$. Requiring all subset sums to be distinct instead gives $H/\ln 2$. The order of limits in these density statements is width first and then $H\to0$. A positive lower bound independent of the source remains open. [Realization in every prime dyad](notes/2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md) · [Sharp density and the contribution of complex pairs](notes/2026-12-13/how-much-weighted-subset-growth-a-bounded-number-of-expanding-places-can-capture.md)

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
