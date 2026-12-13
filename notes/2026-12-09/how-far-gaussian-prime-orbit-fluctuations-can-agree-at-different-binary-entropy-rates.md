# How far Gaussian prime-orbit fluctuations can agree at different binary entropy rates

Put $n=\lceil\log_2 p\rceil$, let $h$ be uniform on the additive frequencies of the prime field and set

    Z = Σ_{0≤i<n} a_i exp(2πi h x^i/p),     Y=|Z|²,
    Σ_i |a_i|²=1,                        M=1/max_i |a_i|².

The weights may depend on the prime and multiplier. A mask of size $M$ with equal normalized weights has exactly this effective size. All logarithms below are natural. At every multiplier of order greater than $2n$, uniformly as $M\to\infty$,

    |E Y^k − k!| ≤ M^(−1/2)     for 1≤k≤c[ln M/ln ln M]^(1/4),             (1)
    ln Pr(Y≥t) = −(1+o(1))t      for 1≪t≤c'[ln M/ln ln M]^(1/4).

Here and below a displayed asymptotic for $1\ll t$ means along every sequence with $t\to\infty$ in the stated range. The constants in (1) are absolute. The estimate uses the quantitative [prescribed-sum bound (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers), whose characteristic-zero input is [Amoroso and Viada, Theorem 6.2](https://doi.org/10.1215/00127094-2009-056). The [earlier centered Cayley moments](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md) cover each fixed moment. Here the moment order increases with the effective size.

For the reduction of a fixed Salem number $1<\beta<2$, the range is much larger. Write $d=\deg\beta$, $H=\ln\beta$, and $B=1+d/H$. At every sufficiently large prime where $\beta$ has a degree-one reduction $x$, uniformly over its weights as $M\to\infty$,

    E Y^k/k! = 1+o(1)              for complex weights and 1≤k≤M^(1/2−ε),
    ln Pr(Y≥t) = −(1+o(1))t         for complex weights and 1≪t≤M^(1/2−ε),
    ln Pr(Y≥t) = −(1+o(1))t         for nonnegative weights and
                                    1≪t≤ c M/[B² ln²(2M)].                  (2)

Here $\epsilon>0$ is fixed and $c>0$ is absolute. For moving Salem sources the first two conclusions still hold when $B=M^{o(1)}$ and $(n-1)H+d\ln(4M)<\ln p$. The estimates include every reduction of the source at that prime. The final part below gives two families with unbounded independent neutral conjugate directions satisfying (2) on the same primes, but with separated fair binary collision rates.

## Counting the moments

Orthogonality expands $E Y^k$ into signed zero sums with $k$ positive and $k$ negative labeled slots, with the corresponding products of coefficients and their conjugates. On the original interval, pairings require the same site with opposite signs when the powers are distinct up to sign. The sum of the weights of all pairing-compatible assignments, counting each assignment once, is nonnegative and lies between

    k! ∏_{j<k}(1−j/M)   and   k!                                           (3)

for $k<M$. The upper counts all bijections between the two sides. For the lower sample $k$ sites independently with weights $|a_i|^2$, and retain the choices with distinct sites before assigning the bijection. Conditional on the first $j$ distinct sites, their total mass is at most $j/M$. Every such assignment has a unique pairing.

Every remaining assignment has a partition into minimal vanishing blocks, including at least one block of size $s\ge3$. There are no singletons. If a minimal block permits at most $C_s$ completions from each prescribed slot and site, Hölder on its solution set bounds the absolute sum of its weights by

    C_s Σ_i |a_i|^s ≤ C_s M^(1−s/2).

Two-slot blocks cost one. At arbitrary prime marks as in (1), the prescribed-sum bound gives $C_s\le\exp(C s^5\ln(2s))$ after the prescribed term is moved to the other side. Repetitions of exponents are permitted. At the range in (1), by decreasing $c$, this is at most $M^{(s/2-1)/4}$ for $3\le s\le2k$. The total deficit, the sum of $s/2-1$ over the nonpair blocks, is an integer at least one. Thus even after counting all at most $(2k)^{2k}=M^{o(1)}$ partitions, the absolute residual is at most $M^{-3/4+o(1)}$. The deficit in (3) is at most $k! k^2/M=M^{-1+o(1)}$. This proves the moment assertion in (1).

## Sorting a primitive return at a Salem number

At a fixed source, every relation arising in these moments is native once

    (n−1)H + d ln(2k) < ln p.                                              (4)

Indeed the norm of a nonzero signed sum with $2k$ slots is at most $(2k)^d\beta^{n-1}$; a modular zero makes this norm divisible by $p$. The same holds for all subsums. Native pairings require equal sites with opposite signs by positivity and strict increase of the real powers. For fixed $H<\ln2,d$, (4) holds eventually even at $k=n$.

Consider $s\ge3$ native terms in a minimal signed relation, with exponents sorted with multiplicities. At any cut with jump $g$, divide the suffix by its smallest power to obtain $U(\beta)\ne0$. Each of its other conjugates has modulus at most $s$, since all other conjugates of $\beta$ have modulus at most one. Its nonzero integral norm gives $|U(\beta)|\ge s^{-(d-1)}$. The prefix at the real embedding has modulus at most $s$ times its largest power. Equality thus gives $g\le d\ln(s)/H$. After any labeled slot has been fixed, a permutation sorting the labels and the $s-1$ successive nonnegative gaps determine all exponents. Hence

    C_s ≤ s! [1+(d/H)ln s]^(s−1).

There are no primitive three- or four-slot relations. A lone term equaling two or more positive terms must strictly exceed each one; applying both real embeddings $\beta,\beta^{-1}$ reverses the order. For two against two, equal sums at the two embeddings give equality of the positive pair sums and of their reciprocal sums. Their products are equal as well, so the two unordered pairs agree.

Suppose $m_s$ nonpair blocks have size $s\ge5$, with $u=\sum_s s m_s$. Outside these blocks the slots must pair, so each sign uses exactly $u/2$ positions inside them. Select the positions, pair the complement and partition the $u$ remaining labels. Dividing the resulting count by $k!$ gives a factor at most

    [k^(u/2)/(u/2)!²] · [u!/∏_s (s!)^(m_s) m_s!]
    ≤ (2√k)^u / ∏_s (s!)^(m_s) m_s!.

This cancels the sorting factorial. After summing over all nonempty choices of block counts, the total absolute weight of the nonpair assignments divided by $k!$ is at most $\exp(\Delta_k)-1$, where

    Δ_k = M Σ_{s=5}^{2k} [2B ln(2s) √(k/M)]^s.                            (5)

Whenever $2B\ln(4k)\sqrt{k/M}\le1/2$, this is bounded by $C M (B\sqrt{k/M})^5$. To see this, retain five factors and sum the convergent series with terms $2^{-(s-5)}\ln^5(2s)$. For complex weights, (3) and (5) give relative error $o(1)$ over the first range in (2), also for moving $B=M^{o(1)}$. With nonnegative weights every term of the moment expansion is nonnegative. For $k\le M/2$, (3) and (5) therefore give

    −O(k²/M) ≤ ln(E Y^k/k!) ≤ Δ_k.

For a fixed source the right side is $o(k)$ throughout the last range in (2) after choosing $c$ small. In particular this gives the logarithmic Stirling asymptotic even when the error in the moment ratio need not vanish.

Here is the tail deduction used in (1) and (2). Whenever $\ln E Y^k=\ln(k!)+o(k)$ uniformly through a range, Markov at $k=\lfloor t\rfloor$ gives the upper tail. Under the law tilted by $Y^k/EY^k$, $Y/k\to1$ in probability for $k\to\infty$ provided the moment estimate also holds at $(1\pm\eta)k$ for each sufficiently small fixed $\eta>0$, with integer rounding. Indeed the logarithm of the positive or negative $\eta k$-moment of $Y/k$ under this law is $k[(1\pm\eta)\ln(1\pm\eta)\mp\eta]+o(k)=O(\eta^2 k)+o(k)$. Markov on each side proves concentration at every fixed relative tolerance. For a lower bound at $t$, take $k=\lceil(1+2\delta)t\rceil$ with fixed small $\delta>0$, restrict to $[(1-\delta)k,(1+\delta)k]$, and undo the tilt. This gives log probability at least $-k[1+\ln(1+\delta)]+o(k)$. Send $\delta\downarrow0$, taking a smaller absolute endpoint in each range with a constant endpoint, or using $\epsilon/2$ in the moment bound for an exponent endpoint.

## Two different binary rates on the same primes

Let $\theta=1.324717\ldots$ be the root of $T^3-T-1$ and let $\phi=(1+\sqrt5)/2$. For each Pisot seed choose Salem numbers $\beta_-,\beta_+$ converging to $\theta,\phi$, respectively, of degrees tending to infinity, from the families $T^m A+A^*$ associated to their minimal polynomials. For large family indices both numbers are below $e^{1/2}$, and $\beta_+>\sqrt2$. [McKee and Smyth, Proposition 2.5](https://arxiv.org/html/2605.19013v1#S2) · [Degree after cyclotomic removal](../../solved-conjectures/research/lehmer-mahler-measure/primitive-units-in-salem-boyd-families.md#consequence-for-fixed-seeds-and-polynomial-length-six)

Fix one such pair. On a positive density of primes splitting completely in their common normal closure, all their reductions have multiplicative order above $\sqrt p$ after discarding a set of density zero. The positive density may depend on the pair. At all sufficiently large such primes, all binary-word equality partitions through width $n$ are exactly the native partitions by (4), or directly by $n^d\beta^{n-1}<p$. [Order of every reduction of a fixed unit](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

At width $l$ the native support has log cardinality $l\ln\beta+O_\beta(\ln(2l))$. The upper follows by packing its embedding boxes at mesh bounded in the fixed field, since differences have nonzero integral norm. For the lower, the two contractions $z\mapsto (z+e)/\beta$, $e=0,1$, cover the interval $[0,1/(\beta-1)]$ by their images. After $l$ iterations each image has length $\beta^{-l}/(\beta-1)$, so at least $\beta^l$ different endpoints are needed. The upper at $l=\lfloor\sqrt{\ln p}\rfloor$ verifies the retained-mark support cutoff. At the full width, write $E_\pm$ for the fair collision entropies. Support bounds $E_-/n\le\ln\beta_-+o(1)$. For the plus family the even sites alone carry $\lceil n/2\rceil$ independent fair bits with injective sums: powers of $\beta_+^2>2$ are superincreasing. Adding the odd-site law can only decrease the collision probability. In particular

    liminf (E_+−E_-)/n ≥ (ln 2)/2 − ln β_-.

Along the families the right-hand side tends to $(\ln2)/2-\ln\theta>0$; the two normalized support logs tend, in the successive limits over primes and then the family index, to $\ln\theta$ and $\ln\phi$.

Both families have unbounded multiplicative rank with the fullest possible independence of their neutral angles. Select one coordinate from each nonreal inverse pair of a Salem number. In any relation whose product is torsion, an automorphism sending a chosen coordinate to the unique exterior root sends every other selected coordinate to modulus one. Taking absolute values forces the chosen exponent to vanish. Iterating shows independence. Thus simultaneous integer powers of every subcollection of these angles have exactly Haar limiting distribution on their full torus by the character criterion. The raw prime observables in both families also satisfy (1)–(2) for every indicated weighting. The two laws can therefore have separated binary entropy rates even with full neutral torus equidistribution and the stated growing-order tests at the original prime word. The proof gives no family whose Salem measure tends to one and supplies no counterexample to a uniform positive binary rate.

## Matching both degrees and the independent-circle moments beyond the Gaussian range

One can choose the two sources at each step to have exactly the same degree and rank. Take the plus sign in both families and use exponents $360m+1$ for the plastic seed and $360m+2$ for the golden seed. The five excluded congruence classes for the former and three for the latter in McKee and Smyth’s Table 3 are all avoided. Thus both displayed polynomials are irreducible Salem polynomials of degree $360m+4$ for large $m$. Both take the value $-2$ at one. Every integral polynomial vanishing at either root then has even value at one, so any signed zero sum has evenly many slots, including repeated slots. Together with the real reciprocal argument this means every nonpair minimal block has at least six slots. [McKee and Smyth, Table 3](https://arxiv.org/html/2605.19013v1#S5.T3)

Let $D_k$ be the exact $2k$-th absolute moment of a sum with the same complex weights and independent uniform circle phases at its sites. Its expansion consists precisely of the pairing-compatible assignments in (3), each counted once. For $t<M$,
```
    D_(t+1) ≥ (t+1)(1−t/M) D_t.
```
Indeed append to the positive list a site absent from both paired lists, and insert its negative occurrence in any of the $t+1$ positions in the other list. The total available squared weight is at least $1-t/M$. The new positive list ends in a singleton site, so deleting its unique mate recovers the insertion and both old lists.

When assigning the nonpair blocks in (5), sum all pairing-compatible assignments of the remaining slots directly, at cost $D_{k-u/2}$. Iterating the last inequality bounds $D_{k-u/2}/D_k$ by $[(k-u/2)!/k!](1-k/M)^{-u/2}$. Consequently (5) bounds $|E Y^k/D_k-1|$ by $\exp(\Delta'_k)-1$, with $\sqrt{k/M}$ replaced by $\sqrt{k/(M-k)}$ throughout its sum. For the matched-degree pair start the sum at six. If $2B\ln(4k)\sqrt{k/(M-k)}\le1/2$, factoring out six powers gives $\Delta'_k\le C M(B\sqrt{k/(M-k)})^6$. Thus for either fixed source and every choice of complex weights,
```
    E Y^k / D_k → 1 uniformly for k=o(M^(2/3)/B²).                          (6)
```
The same conclusion holds on moving sources from these families whenever $B=M^{o(1)}$, $k=o(M^{2/3}/B²)$ and (4) holds. For a general Salem source the sum beginning at five gives the corresponding range $k=o(M^{3/5}/B²)$ under the same conditions. In both cases (3) gives $\ln D_k=\ln(k!)+o(k)$ for $1\ll k=o(M)$, so the tilted tail argument applies throughout these enlarged ranges, with the same complex weights. This compares to the independent-phase law even past the scale at which repetitions can change its moment by a large factor. The common retained-prime construction and the separated binary entropy rates above continue to apply at every matched degree.
