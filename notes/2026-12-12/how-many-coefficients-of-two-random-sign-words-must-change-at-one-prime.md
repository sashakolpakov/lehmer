# How many coefficients of two random sign words must change at one prime

Choose an $m$-bit prime uniformly and independently choose two width-$`m`$ words of independent fair signs. A repair may change a coefficient to either of its other two values in $`\{-1,0,1\}`$. For $0<\eta<1/2$, let $B_m(\eta)$ be the probability that at most $\lfloor\eta m\rfloor$ repairs in each word make their polynomials vanish at the same $x\in\mathbb F_p^\times$ of order greater than $m^{4/3}$. The words, repairs and mark are all in the ordinary power basis $1,x,\ldots,x^{m-1}$.

Lehmer's conjecture holds if and only if **there exists one fixed $\eta>0$ for which $\liminf_m B_m(\eta)=0$**. Under the gap one has the stronger bound $B_m(\eta)\le e^{-c m}$ for some positive $c,\eta$. If the gap fails, then for *each* $\eta>0$ there is a fixed positive fraction of the primes in every sufficiently large dyadic interval at which the conditional success probability tends to one exponentially. At those primes even the same multiplier can be fixed before drawing the two words. This formulation replaces a requested exponential estimate by a qualitative vanishing statement at fixed positive edit tolerance.

## Distance of a full sign word from an integral relation

For a fixed nontorsion unit $\alpha$ let $\mathcal R_m(\alpha)$ be the ternary coefficient words of width $m$ whose value at $\alpha$ is zero. Let $D_m$ be the Hamming distance from a uniform full sign word $E$ to this family. For all sufficiently small $H=\log M(\alpha)$ there are absolute constants such that

```math
 (1-o_{H\to0}(1))\frac{H}{\log(1/H)}
 \ \le\ \liminf_m\frac{\mathbb E D_m}{m}
 \ \le\ \limsup_m\frac{\mathbb E D_m}{m}
 \ \le\ C H\log(1/H).                                                  \qquad (1)
```

The lower bound follows by listing all patterns of erased and flipped sites of total size at most $\xi m$, where $0<\xi<1/2$. There are at most $\exp[m(h(\xi)+\xi\log2)+O(\log(2m))]$ such patterns, with $h$ binary entropy. For any fixed pattern the remaining signs are independent and fair. At a prescribed mask of at least $(1-\xi)m$ sites their native zero atom is at most $\exp[-(1-\xi)mH(1-Ce^{-c/H})]$: translate and double a fair binary sum, then apply the arbitrary-mask peak bound. At $\xi=(1-\epsilon)H/\log(1/H)$ the pattern entropy divided by $H$ tends to $1-\epsilon$. Thus for each fixed $\epsilon>0$ and sufficiently small $H$, $\Pr(D_m\le\xi m)$ decays exponentially in $m$. [Peak estimate on prescribed sites](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

For the upper bound, independently delete each coefficient of $E$ with probability $u$, $KH\le u\le1/8$. Let $r_E$ be the conditional probability of a native return with at most $2um$ deletions. Its mean is at least $\exp[-m(H+H e^{-a u/H})-o_\alpha(m)]$ on the exponential scale: the unrestricted mean has this lower bound, and the binomial probability discarded is $e^{-c um}$, negligible on increasing the absolute $K$. [Dense-mask estimate, equation (5)](how-dense-a-returning-signed-polynomial-can-be-at-a-small-unit.md#propagation-down-to-a-linear-density-of-missing-positions)

To bound its second moment, take two conditionally independent deletion masks on the same sign word and drop the constraint on the number of deletions. The single-site joint characteristic function on the two character tori is the real part of $\prod_{j=1}^2(u+(1-u)e^{2\pi i y_j})$. In absolute value this is at most the product of $`\exp[-8u(1-u)\|y_j\|^2]`$ over the two lanes, since a single squared modulus is $1-4u(1-u)\sin^2(\pi y_j)$. The two scalar integrals factor. The power-progression Gaussian estimate with $r$ nearest $1/(2H)$ gives
$\mathbb E_E r_E^2\le \exp[-2mH+C mH e^{-c u/H}]$ throughout the range. The Poisson error is uniform since the scalar coefficient divided by $H$ is bounded below by a sufficiently large absolute constant. [Scalar Fourier bound, equations (3) and (4)](how-often-a-disagreement-mask-has-too-many-returning-signs.md#a-scalar-fourier-bound)

By Cauchy–Schwarz the family $`G=\{E:r_E>0\}`$ of full sign words has probability at least $\exp[-C mH e^{-c u/H}-o_\alpha(m)]$. Distance $d(E,G)$ is 1-Lipschitz on the fair cube. Bounded differences yields $\Pr(E\in G)\le\exp[-2(\mathbb E d(E,G))^2/m]$ by its lower tail. Every member of $G$ admits a repair by at most $2um$ deletions. Consequently

```math
       \frac{\mathbb E D_m}{m}\le
                2u+C\sqrt H e^{-c u/(2H)}+o_{m\to\infty,\alpha}(1).
```

Taking $u$ a sufficiently large constant times $H\log(1/H)$ proves (1). Also $D_m$ itself is 1-Lipschitz, so deviations above its mean by $z m$ have probability at most $e^{-2z^2 m}$. A word within the resulting distance of a return can use both flips and deletions.

## Transfer of the edit test

If Lehmer's gap holds, first fix the two edit patterns, each specifying the positions to erase and to flip. The two resulting signed polynomials are independent, have at least $(1-\eta)m$ terms, and have unit leading and trailing coefficients after removing initial monomials. Expose the first polynomial. It has at most $m$ candidate irreducible unit factors. For every nontorsion factor the probability the second polynomial vanishes there is at most $e^{-c_0(1-\eta)m}$ by the fixed positive measure gap and the arbitrary-mask atom bound, uniformly in the patterns. At large $m$ cyclotomic factors have no eligible scalar roots. For each pair of fixed realized polynomials the exceptional probability of a common scalar root belonging to a factor of the first which does not divide the second is $O(m\log(2m)2^{-m})$ by the nonzero-resultant bound over the prime interval. Multiplying by the two pattern counts from the proof of (1) and choosing $\eta$ so that $2(h(\eta)+\eta\log2)<\min(c_0/2,\log2/2)$ gives the claimed exponential estimate. [Order cutoff and resultant charge](two-signings-on-exactly-one-quarter-of-the-positions-at-one-prime.md#transfer-to-the-prime-test)

If the gap fails, fix $\eta>0$ and choose a fixed nontorsion unit of sufficiently small positive $H$ that the right side of (1) is below $\eta/3$. At all sufficiently large widths, both random words have native repairs of size at most $\eta m$, with probability $1-2e^{-c\eta^2m}$. A positive fraction depending on this fixed unit of the $m$-bit primes has an eligible scalar reduction of it. Choose one such root at each such prime. Every native repair is a modular repair there, independently of the choice of sign words. This proves $\liminf_m B_m(\eta)>0$. The open assertion is that the liminf vanishes for some positive tolerance. [Degree-one primes and exclusion of low order](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

## An unconditional repair tolerance

For sufficiently large widths there are absolute constants $c_1,c_2>0$ such that

```math
 \eta_m=c_1\frac{(\log\log m)^2}{(\log m)^3}
 \qquad\Longrightarrow\qquad
 B_m(\eta_m)\le\exp\!\left[-c_2m
             \left(\frac{\log\log m}{\log m}\right)^3\right].           \qquad (2)
```

More precisely write $h_m$ for the smallest positive log measure of a nontorsion unit through degree $m$ (with $m\ge2$). When $h_m$ is below a fixed sufficiently small absolute cutoff, uniformly in $0<\eta<1/2$ one has

```math
 B_m(\eta)\le C m^C e^{2m(h(\eta)+\eta\log2)}
  \left(\exp[-2(1-\eta)m h_m+C m h_m e^{-c/h_m}]+e^{-c_0m}\right).    \qquad (3)
```

Thus along a sequence with $h_m\to0$, the event still has probability $\le e^{-c_\epsilon m h_m}$ even when each of the two words permits $\eta m$ edits with $\eta=(1-\epsilon)h_m/\log(1/h_m)$, for any fixed $0<\epsilon<1$ and sufficiently large widths.

To prove (3), fix the two edit patterns. For each candidate $F$ of degree $d$ and small log measure $H$, the two retained sign words on predetermined masks $J_1,J_2$ are independent. The flipped signs are fair as before. The scalar atom estimate at each mask has lower bound on the negative logarithm
$|J_i|\log(D_\sigma/D_\tau)/r+R_i\log D_\tau$ with $\sigma^2=r/4$, $\tau=\sigma e^{-rH}$ and the sum of progression ranks divided by $r$ denoted by $R_i$. With the progression stride $k=re$ used in that estimate, partition the original positions into consecutive intervals of length $rd$ and a possible last shorter interval. In each such interval every stride progression has at most $d/e$ consecutive powers before the erasures, hence all retained powers within that progression are independent there. Taking the most occupied interval shows
$R_i\ge |J_i|/(r\lceil m/(rd)\rceil)\ge(1-\eta)\min(d,m/r)/2$. When $rd\ge m$ one has exactly $R_i=|J_i|/r$. [Arbitrary-mask rank estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Use $r$ nearest $1/(2H)$ and separately $r=\lceil m/d\rceil$ as in the finite degree bound. Summing over the two masks and selecting the stronger inequality gives at least
$2(1-\eta)m H-CmH e^{-c/H}+c d\log(e/\max(H,d/m))$ for the joint negative log probability. The degree term pays for the bounded-measure catalogue. Above the fixed cutoff, expose the first word and use the prescribed-mask bound on the second as before. Sum the accidental-prime charge and union over edit patterns to obtain (3). For $h_m$ above the fixed cutoff the same simple exposure gives an absolute exponential upper before the pattern count. Finally $h_m\gg(\log\log m/\log m)^3$ by Dobrowolski. The entropy cost for $\eta_m$ in (2) is at most a sufficiently small constant times that lower bound on choosing $c_1$ small. This proves (2) in both regimes; a fixed positive tolerance remains open. [Finite degree estimate](which-degrees-can-account-for-a-slow-four-subset-prime-return.md) · [Dobrowolski's theorem](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

## Fixed-source threshold and deterministic block orderings

The mean distances $\mathbb E D_m$ are subadditive by concatenating repairs of adjacent independent blocks, using that multiplying a zero by a power still gives a zero. Hence $d(\alpha)=\lim_m\mathbb E D_m/m$ exists and satisfies (1). At every fixed source with $H<\log2$ and every sufficiently large $m$, its entire ternary relation family is exactly the relation family at any scalar reduction modulo any $m$-bit prime: for a nonreturn the nonzero integer norm is at most $m^{\deg\alpha}e^{(m-1)H}<2^{m-1}$. At each such fixed mark, for both full sign words, the repair probability tends exponentially to zero at any tolerance strictly below $d(\alpha)$ and to one at any tolerance strictly above it. This uses bounded differences for each word.

One can eliminate the random input words in the qualitative criterion by allowing adversarial rearrangement of a single prescribed finite list. For each $k$ let $m=k2^k$. Form a word by concatenating all $2^k$ distinct sign words of length $k$, each exactly once, in any order. Consider the following event over the uniform $m$-bit prime alone:

* There exists an eligible $x$ at which **every ordering** of this list can be repaired using at most $\eta m$ edits.

The conjecture is equivalent to this event having liminf probability zero at some fixed positive $\eta$ as $k\to\infty$. If the gap fails, choose a fixed source with $d(\alpha)<\eta/2$. At every sufficiently large $k$ its minimal repairs on the $2^k$ individual blocks have total size exactly $2^k\mathbb E D_k<\eta m$. Choose these repairs once. They work at the same scalar reduction for every ordering, since each repaired block is a zero before any concatenation. A positive fraction of the $m$-bit primes admit an eligible reduction at every large $k$.

Under the gap, test two independent uniform orderings. The event above implies their simultaneous repair at one eligible mark. A uniform ordering is a fair $m$-bit word conditioned on the $2^k$ successive blocks all being different. The conditioning probability is $(2^k)!/(2^k)^{2^k}=\exp[-O(m/k)]$, hence two such conditionings cost $\exp[o(m)]$. The preceding exponential upper bound survives. Thus it suffices to exclude a single multiplier that works for every arrangement of the same list, for a fraction tending to one of the primes along some sequence of widths. The proof of that exclusion remains open.

## Exact finite cyclic model for the least mean distance

Let $`d_*=\inf_\alpha d(\alpha)`$ over nontorsion algebraic units. It is positive exactly when Lehmer's conjecture holds: the lower pattern-count proof using the uniform arbitrary-mask atom estimate gives a common positive mean distance under a gap, and (1) gives the converse. The infimum has an exact finite-group approximation with no accidental common roots at all. At width $k$ take primes $p>(2k)^{2k}$ and scalar marks of order greater than $k^{4/3}$. At such a mark compute the mean normalized distance $\delta_k(p,x)$ from the $2^k$ full sign words to the ternary words vanishing there. For all sufficiently large $k$,

```math
 \min_{p>(2k)^{2k},\ \mathop{\mathrm{ord}}_p(x)>k^{4/3}}\delta_k(p,x)
     =\inf_{\alpha}\frac{\mathbb E D_k(\alpha)}k
     \ \longrightarrow\ d_* .                                         \qquad (4)
```

If the mark has a nonzero ternary return $A$, pick any monic irreducible factor $F$ of $A$ vanishing there, after removing a power of $T$. It is nontorsion by the order cutoff. For every other ternary polynomial $V$ of width $k$, if $F\nmid V$ then its resultant with $F$ has absolute value at most $k^{\deg F}M(F)^{k-1}\le k^{3k/2}<p$, since $M(F)\le M(A)\le\sqrt k$. Consequently the entire ternary zero family at $x$ is exactly the native family of $F$. If there is no nonzero return the mean normalized distance is one. Conversely, for any fixed source with a nonzero return at width $k$, there exist arbitrarily large primes with eligible scalar reductions, preserving its whole width-$`k`$ relation family by the same norm bound. There are only finitely many possible relation families at fixed width; a minimum is attained. This proves the finite equality. Subadditivity gives $\mathbb E D_k(\alpha)/k\ge d(\alpha)$ for every $k$. Taking the width limit first at any fixed almost-minimizer for $`d_*`$ proves the convergence in (4). Along dyadic widths these minima decrease monotonically by concatenation. Thus the question is also whether the computable sequence of finite minima stays bounded away from zero. At a given width it suffices to enumerate irreducible factors of the finitely many ternary polynomials and to include the no-return case. Proving a positive limit remains open.

## An exact tolerance that already fails on half the primes

For $\phi=(1+\sqrt5)/2$ the limiting mean repair distance is
$d(\phi)=2931/15661=0.1871527999\ldots$. Thus for every $\eta>2931/15661$ we have $\liminf_m B_m(\eta)\ge1/2$ unconditionally. Half of the primes in each large dyadic interval asymptotically split in $\mathbb Q(\sqrt5)$, and orders at most $m^{4/3}$ carry total log weight $O(m^{8/3})$, negligible relative to $2^m$. On the remaining split primes, both roots have the same ternary relation family as $\phi$ for large widths, and the two-word success probability at either chosen root tends to one exponentially. Below the stated tolerance it tends to zero exponentially at either of those specified roots.

Here is the exact computation. Evaluate a prefix from high to low, with state $S\mapsto\phi S+c$ for a proposed ternary digit $c$. Every accepting path begins and ends at zero. A prefix of an accepting path satisfies $|S|<\phi$ by bounding its remaining digits backward. At the other embedding its value satisfies $|S'|<\phi^2$ by bounding the digits already read forward. Writing $S=a+b\phi$, subtraction of the conjugates gives $|b|<2$. Inspecting the three possible $b$ in the two open intervals gives the five states $-1,\phi-1,0,1-\phi,1$. Keeping transitions among these states and requiring start and finish at zero recognizes exactly all returning ternary words.

For each full input sign keep the least edit cost ending in each of the five states. Traversing a legal edge costs zero for the same sign or one for a different digit. Normalize the five costs by subtracting the new cost at zero after each step and retain that increment as a reward. The two equally likely input signs give a Markov chain on 39 reachable normalized vectors with a unique closed communicating class of 36 vectors. The sum of rewards is exactly the minimum edit cost. Solving the stationary system over the rationals on the closed class gives mean reward $2931/15661$; the finite-chain Cesàro mean of expected rewards from the initial state has this limit. The verifier enumerates all transitions, checks the class decomposition and stationary probability, and independently enumerates all ternary zeros and full input signs through width seven. [Exact verifier](verify_golden_sign_repair_distance.py)

At $\eta=d(\phi)$ itself, the contribution from these same primes gives $\liminf B_m(\eta)\ge1/8$. To justify the boundary, first enter the recurrent class; the initial delay has an exponential tail. Fix a recurrent state. The excursions from that state have independent, identically distributed length and total integer reward, with exponential tails. The centered excursion reward is the reward minus $d(\phi)$ times the length and has mean zero by the finite-chain stationary mean formula. It has strictly positive variance: if every closed walk from that state had zero centered reward, inserting any accessible cycle between paths out and back would force every simple cycle to have mean reward $2931/15661$. Its integer reward and length at most $36$ preclude this. The iid central limit theorem for successive centered excursion rewards gives a nondegenerate normal limit on the $\sqrt m$ scale for the reward accumulated by step $m$. Indeed the excursion count divided by $m$ tends to the reciprocal mean length; replacing it by the deterministic nearest count in the centered sum changes that sum by $o_{\rm prob}(\sqrt m)$ by the maximal inequality for iid centered increments. The unfinished excursion and initial delay are negligible at this scale by their exponential tails. Hence a single full word is within $\lfloor d(\phi)m\rfloor$ of a return with limiting probability $1/2$. The two words are independent at the fixed scalar root, giving $1/4$ on an asymptotic half of the primes.
