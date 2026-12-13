# How many multipliers does one short binary word force?

At a prime $`p`$, write $`n=\lfloor\log_2 p\rfloor`$ and let $`K_T(y)`$ count the distinct binary subset sums of $`1,y,\ldots,y^{T-1}`$. Fix $`0<u<\ln2`$. A mark has multiplicative order greater than $`p^{1/3}`$ and satisfies $`\ln K_n(y)\le un`$. Connect marks related by $`y^a=z^k`$ with $`1\le a,k\le n`$. Any class using the larger exponent cutoff $`n^4`$ also contains all these neighbors.

For every $`\delta>0`$, there is a constant $`c_\delta>0`$ and a set of primes of lower relative density at least $`1-\delta`$ on which the following holds simultaneously for all $`y,T,u`$. Suppose $`y`$ has the required order, $`1\le T\le n`$, and $`E=\ln K_T(y)\le uT/16`$. Then $`y`$ is a mark and its class contains at least

```math
                         c_\delta u^2\,\frac{nT}{E^2}                    \tag{1}
```

marks of exactly its own order. The same density assertion holds on prime dyads. The input to (1) is a single subset-sum count in the given prime field.

## Counting the reduced fractions

Put $`J=\lfloor uT/(8E)\rfloor\ge2`$. For $`1\le a\le J`$, a binary word of length $`b=\lfloor T/a\rfloor`$ at $`y^a`$ embeds in the original length-$`T`$ word by filling the unused sites with zeros. Since $`E\ge\ln2>u`$, one has $`b\ge T/(2a)`$. By partitioning into blocks of at most $`b`$ digits, every length $`m\ge b`$ satisfies

```math
                   \ln K_m(y^a)\le\lceil m/b\rceil E
                      \le 4maE/T\le um/2.                               \tag{2}
```

In particular $`y`$ itself passes at width $`n`$. Whenever $`k\le an/(2T)`$, every $`k`$th root $`z`$ of $`y^a`$ passes. Indeed each residue class of positions modulo $`k`$ has at least $`b`$ sites, and the product of the class support sizes bounds the full support. This argument also holds in characteristic zero.

If $`(a,p-1)=(k,p-1)=1`$, there is a unique such $`z`$ and it has the order of $`y`$. If two fractions yield the same $`z`$, then the order divides $`ak'-a'k`$. The absolute value of this integer is at most $`n^2<p^{1/3}`$ for sufficiently large primes. Thus distinct reduced fractions give distinct marks.

Here are the uniform details for counting the fractions. Fix a large integer $`B`$, put $`Q=\prod_{q\le B}q`$ over primes and $`\rho=\varphi(Q)/Q`$. On sufficiently large dyads $`X<p\le2X`$, Brun–Titchmarsh gives

```math
  \mathbb E_X\sum_{B\lt q\le n,\ q\mid p-1}\frac1q
              \ll\sum_{q>B}\frac1{q(q-1)}\ll 1/B.
```

Mertens' theorem gives $`\rho\gg1/\ln(2B)`$. By Markov, after removing an upper dyadic proportion $`O(1/(B\rho^2))`$, the reciprocal sum is at most $`\rho^2/100`$. Fix $`B=B(\delta)`$ making this proportion below $`\delta`$ and $`\sum_{q>B}q^{-2}<\rho^2/100`$. These tests are independent of $`T,y,u`$.

Take $`J/2\le a\le J`$ and $`1\le k\le K=\lfloor Jn/(8T)\rfloor`$, so that $`k\le an/(2T)`$. For $`J,K`$ above a fixed threshold depending on $`B`$, periodicity modulo $`Q`$ gives at least $`\rho J/3`$ and $`\rho K/2`$ respective choices coprime to $`Q`$. Divisibility of either coordinate by a larger prime of $`p-1`$ removes at most $`2JK\rho^2/100`$ pairs. The two coordinates sharing any prime greater than $`B`$ costs at most $`JK\sum_{q>B}q^{-2}`$. This retains $`\gg_B JK\gg_B J^2 n/T`$ reduced fractions. If either size lies below the threshold then $`J=O_B(1)`$, since $`K\ge J/8-1`$. Use $`a=1`$ and $`k\le n/(2T)`$. The same period count and reciprocal-sum bound retain $`\gg_B n/T`$ choices whenever $`n/T`$ exceeds a sufficiently large constant. At bounded $`n/T`$, $`y`$ itself suffices after adjusting the constant. This proves (1).

## A weight measured from the actual binary sums

A division line is a one-dimensional rational subspace of the algebraic units modulo roots of unity tensored with $`\mathbb Q`$. For an actual nontorsion line $`L`$, define

```math
 B_L(u)=\inf_{\substack{\beta\in L,\ \beta\ \mathrm{nontorsion}\ \mathrm{unit}\\
                        T\ge1,\ \ln K_T(\beta)\le uT/16}}
                   \frac{(\ln K_T(\beta))^2}{T}.                       \tag{3}
```

Membership includes all representatives modulo roots of unity. The value is invariant under conjugation. Let $`A_{[L]}(u)`$ denote the expected total of the normalized limiting class sizes on the Galois orbit of $`L`$. At any fixed sufficiently small $`u>0`$, if the infimum is taken over a nonempty set, then

```math
                        A_{[L]}(u) B_L(u)\gg u^2.                       \tag{4}
```

To see this, fix an eligible $`\beta,T`$. For each $`1\le a\le J`$ and $`k\le an/(2T)`$ coprime to $`a`$, take every $`k`$th root of every conjugate of $`\beta^a`$. They satisfy (2). Sets from different reduced fractions are disjoint because their elements have absolute logarithmic height $`a h(\beta)/k`$, where $`h(\beta)>0`$. Each fraction gives all roots of a rational polynomial, hence at least one fixed point on average by Burnside's lemma. With $`J,T`$ held fixed as $`n\to\infty`$, the number of fractions divided by $`n`$ tends to $`(2T)^{-1}\sum_{a\le J}\varphi(a)\gg J^2/T`$. The fixed-line convergence of the complete native fixed-point count gives this lower bound for $`A_{[L]}(u)`$. The orbit has finite mean under the fixed-line upper estimate, so its $`B_L(u)`$ is positive. Optimizing proves (4). [Fixed-line mean and its upper bound](a-bivariate-polynomial-forces-divergence-of-the-total-slow-multiplier-count.md#the-contribution-of-a-single-primitive-line-orbit) · [Fixed-point comparison](the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md#from-one-finite-list-to-its-limiting-random-vector)

For a primitive unit $`\alpha`$ on the line, put $`d=[\mathbb Q(\alpha):\mathbb Q]`$, $`H=\ln M(\alpha)>0`$ and $`D=\frac12\ln^+(d/|\mathrm{disc}(P_\alpha)|^{1/d})`$. If $`H\le u/32`$, taking a width $`T\ll d(1+\ln(1/H)+D)/H`$ with $`\ln K_T(\alpha)\le2HT`$ in (3) gives

```math
 B_L(u)\ll dH(1+\ln(1/H)+D),\qquad
 d A_{[L]}(u)\gg\frac{u^2}{H(1+\ln(1/H)+D)} .                         \tag{5}
```

The width follows directly from the zonotope bound $`\ln K_T\le TH+d\ln(e(1+T/d))+dD`$ by taking the implied constant sufficiently large. In particular if failure supplies infinitely many distinct orbit representatives with $`H\to0`$ and bounded $`HD`$, the sum of the degree-weighted orbit masses diverges. The bound also gives the corresponding reciprocal-series criterion without a common bound on $`HD`$. [Zonotope estimate (5)](../../solved-conjectures/research/lehmer-mahler-measure/the-discriminant-in-the-loss-between-binary-word-lengths.md#the-first-width-at-which-the-count-approaches-the-mahler-rate)

There is an observable failure test with no discriminant hypothesis. At a prime use the full graph classes at width $`n`$, and define $`B_{p,L}(u)`$ by minimizing (3) over their members and prefixes $`T\le n`$, with default $`n+1`$ for an empty choice. Multiply each class size divided by $`n`$ by this weight and sum over classes. Under failure of Lehmer the bounded-cutoff lower prime means of this weighted total diverge as the cutoff grows, at every sufficiently small fixed $`u>0`$. In fact choose arbitrarily many primitive line orbits with $`H\le u/32`$. On the exact census primes the prefixes lift with the identical binary partition and the classes are the corresponding native lines. Thus every observed eligible prefix has cost at least its native $`B_L(u)`$. For any fixed finite selection, all default weights exceed those fixed constants eventually. Fixed-line distributional convergence transfers each bounded truncation of the deterministic lower weighted sum. By (4) each eligible Galois orbit adds $`\gg u^2`$ in its expectation when the truncation grows. Take arbitrarily many orbits. Under Lehmer all bounded truncations vanish in prime mean at a sufficiently small fixed rate, by the native lift and the binary growth lower bound. The unweighted total at all small rates remains open. [Census and class identification](removing-the-largest-multiplicative-classes-of-slow-binary-sums.md) · [Limiting class sizes](the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md)
