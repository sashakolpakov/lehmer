# How many primitive signed relations small binary support forces

Let $x\ne0$ modulo a prime $p$, and let $Y_n(x)$ count the binary subset sums of the first $n$ powers of $x$. A primitive signed relation is a finite signed zero sum on distinct sites such that no proper nonempty signed subsum with the same signs vanishes. Normalize a relation by shifting its lowest site to zero and making the coefficient there positive. Write $B_{t,n}(x)$ for the number of normalized primitive relations of weight $t$ and exponent span below $n$. Define the translation-weighted count

```math
 \overline B_{t,n}(x)=\sum_P\left(1-\frac{\deg P}{n}\right)
                     \le B_{t,n}(x),
```

where the sum runs over these normalized signed polynomials. Put $h=n^{-1}\ln Y_n(x)$. For every $0<z\le1$ the prime cyclic group itself satisfies

```math
    h\ge z\ln2\left[1-\sum_{t=2}^n\overline B_{t,n}(x)(z/2)^{t-1}\right].   \tag{1}
```

In particular when $h\le(\ln2)/2$ there is a weight $2\le t\le n$ with

```math
              \overline B_{t,n}(x)\ge\left(\frac{\ln2}{3h}\right)^{t-1}.     \tag{2}
```

Thus concatenating, translating or changing the overall sign of a single primitive identity cannot account for the quantity in (2). The bound concerns different normalized signed identities at a single weight. Along any sequence of primes with $n=\lceil\log_2p\rceil$, multiplicative order at least $\epsilon n$ and $h\to0$, the weight witnessing (2) tends to infinity. More precisely it satisfies

```math
      \left(\frac{\ln(1/h)}{\ln\ln(1/h)}\right)^{1/4}\ll t\ll nh
```

for sufficiently small $h$. The constants in the threshold for $h$ may depend on $\epsilon$.

The earlier collision-entropy estimate gives the stronger asymptotic base $2/h$ when applied with the support upper bound and uniform fixed-weight estimates. It also gives disjoint collections of relations. The masked Shannon argument below gives the explicit finite constants in (1) and (2). The disjoint-window argument realizes a Cartesian product of large stars in a single binary fiber. [Collision entropy and the whole primitive return spectrum](../2026-12-09/the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md)

## Counting the primitive switches compatible with one word

Select a mask of the $n$ sites by independent retention with probability $z$. At its selected sites draw independent fair bits, and call the resulting word $X$. Conditional on its mask, $X$ is uniform and the entropy of its endpoint equals the input entropy minus the expected logarithm of its fiber size. Each other word in the fiber differs from $X$ on a signed zero sum. Repeatedly removing minimal nonempty vanishing signed subsums partitions that difference into disjoint primitive relations. Each of those relations is compatible with $X$: all changed sites were selected, and the bits of $X$ on them give one of the two permitted orientations. Conversely, switching a compatible relation preserves the endpoint. [Primitive switches of binary words](primitive-switches-preserve-the-binary-fiber-marginals.md)

If $C(X)$ translated relations are compatible with $X$, its fiber has at most $2^{C(X)}$ words. Each other word can be obtained by switching some disjoint collection of these $C(X)$ relations, and one chosen collection of compatible disjoint supports determines the resulting word. A specified translated primitive relation of weight $t$ is compatible with probability $z^t2^{1-t}$. A normalized signed relation of degree $a$ has exactly $n-a$ fitting translations. Consequently

```math
 \frac{\mathbb E C(X)}{n}
        = z\sum_{t=2}^n\overline B_{t,n}(x)(z/2)^{t-1} .
```

The expected conditional log support of the masked sums is at least their conditional endpoint entropy. It is at most $\ln Y_n(x)$ because every masked sum is also a full-width sum. Inserting the expectation of the fiber bound gives (1) and also the stronger inequality with the expected masked log support per site on its left. For (2) take $z=2h/\ln2$. The resulting series is at least $1/2$. If every $\overline B_{t,n}$ were below the claimed size, the sum would be smaller than $\sum_{j\ge1}(1/3)^j=1/2$, a contradiction.

## Why the rich weight cannot stay bounded

For the high-order small-support sequence the measured-rank theorem gives one marked nontorsion unit $\alpha$ with degree $O(nh)$ and log Mahler measure $O(h)$; the order condition suffices since the binary rank is at most $nh/\ln2$. Every modular signed return of weight $t$ with $h\ln(2t)$ sufficiently small then holds natively. Otherwise its absolute norm, divisible by $p$, would have logarithm at most $O(nh\ln t+nh)<\ln p$. A primitive modular return that holds natively is primitive there, since any vanishing proper subsum would reduce. [Marked unit at the measured binary rank](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank)

A normalized primitive weight-$`t`$ relation at any nontorsion algebraic number gives a nondegenerate sum of $t-1$ signed powers equal to one, by moving the zeroth term to the other side. Ordered positive exponents and signs are recovered from the signed powers since the base is nontorsion. The multiplicative group $`(\{\pm\alpha^j:j\in\mathbb Z\})^{t-1}`$ has rank $t-1$. Amoroso and Viada bound the number of patterns by $(8(t-1))^{4(t-1)^4(2t-1)}$ for $t\ge3$. Weight two admits no relation at a nontorsion unit. If $h\ln(2t)$ is above the lifting threshold, $t$ already exceeds the displayed lower bound for small $h$. Otherwise combining the unit-equation estimate with (2), then dividing by $t-1$, yields $\ln(1/h)\ll t^4\ln(2t)$, which implies the claimed lower bound. For the upper bound, there are at most $2^{t-1}\binom{n-1}{t-1}$ normalized signed patterns of weight $t$. Use (2) and $\binom{n-1}{t-1}\le(e(n-1)/(t-1))^{t-1}$ to get $t-1\le6e(n-1)h/\ln2$. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

## Simultaneously switchable patterns on disjoint windows

There is also a deterministic statement for an arbitrary nonempty set of sites $R$ in the original window. Set $u_R=(\ln Y_n)/|R|$. If $u_R\le(\ln2)/2$, then some $t$ has at least

```math
                     \left(\frac{\ln2}{3u_R}\right)^{t-1}
```

different normalized primitive patterns each having a translate contained in $R$. In fact one can weight each pattern by the number of its translates in $R$ divided by $|R|$. This weight is at most one because its first site must lie in $R$. Repeat the proof of (1) with a Bernoulli mask inside $R$, normalized by $|R|$, and bound its log support by $\ln Y_n$. Setting $z=2u_R/\ln2$ gives the assertion exactly as in (2). The statement holds for every choice of the omitted sites.

For instance, take any integer $k=k(n)$ with $kh\to0$ and split the first $k\lfloor n/k\rfloor$ sites into $k$ equal consecutive intervals. Each interval has the same family of normalized patterns, since multiplication by a power of $x$ preserves the zero sums and all their proper subsums. Write $u=(\ln Y_n)/\lfloor n/k\rfloor=(1+o(1))kh$. There is a **single weight** $t$ for which each interval admits at least $D=(\ln2/(3u))^{t-1}$ different normalized primitive patterns. On the high-order sequence above, $t\gg (\ln(1/u)/\ln\ln(1/u))^{1/4}$ by the same norm and unit-equation argument: the original source still lifts every relation when $h\ln(2t)$ is sufficiently small. The bound from counting all normalized patterns inside one interval also gives $t\ll nh$.

Join two words in the same binary fiber when their signed difference is primitive. Then a **single fiber** contains the Cartesian product of $k$ copies of a star with at least
```math
                 J=\left\lceil\left(\frac{\ln2}{6u}\right)^{t-1}\right\rceil
```
leaves apiece as a subgraph. For each of the at least $D$ patterns choose one placement in the first interval. A uniformly random binary word on this interval permits the switch at each chosen placement with probability $2^{1-t}$. Some center word thus permits at least $J$ distinct primitive switches, each leading to a distinct word in its fiber since the normalized shapes differ. Copy this center word and its indicated leaves to all $k$ intervals, and fix the trailing sites. Every combination of centers and leaves has the same full endpoint by separate equality in each interval. Distinct combinations are distinct words, and changing a center to a leaf in one interval is an edge of the full primitive-switch graph. This gives the product and at least $(1+J)^k$ vertices in that fiber.

In particular take $k=\lfloor h^{-a}\rfloor$ for any fixed $0<a<1$. The lower bound on $t$ implies that $J$ exceeds every fixed power of $1/h$. In the same fiber one may choose a different normalized shape in every interval in at least $(J-k+1)^k$ ways at sufficiently small $h$. Each such choice yields $k$ disjoint switches that can be performed in any combination about the common center word.

## A uniform bound at each fixed order of the masked expansion

For a nontorsion algebraic unit the small-density expansion of the expected log binary support has coefficients given by the sums over normalized finite sets of the mixed differences $a(I)=\sum_{J\subseteq I}(-1)^{|I|-|J|}\ln|S_J(\alpha)|$. The absolute sum of those coefficients at any fixed size $t$ is bounded in terms of $t$ only, uniformly in the field and unit. [Expansion for a positive fraction of ordinary power blocks](the-binary-growth-rate-after-retaining-a-positive-fraction-of-power-blocks.md#coefficients-from-finite-sets-of-positions)

To see this, make a hypergraph on the sites of $I$ with an edge at the support of each primitive signed relation contained in $I$. If this hypergraph is disconnected, the equality partition on every subset $J\subseteq I$ is a product over the components: every signed equality partitions into disjoint primitive subsums, each in one component, and independent component equalities give the converse. Thus $a(I)=0$ when $t\ge2$ and there is more than one component. For a connected set, start with its normalized site zero and grow it by at most $t-1$ edges, each meeting the previous sites and contributing at least one new one. There are only boundedly many normalized edge shapes of sizes at most $t$ by the uniform unit-equation bound. Choose one old site, one of at most $t$ offsets of the chosen shape to place there, and its normalized shape. This gives a bound depending only on $t$ for the total number of normalized sets that can contribute. Finally $|a(I)|\le2^tt\ln2$. This proves the fixed-order statement. The available bounds on the number of patterns grow much faster than exponentially with $t$ and do not supply the uniform positive exponent in Lehmer's problem.
