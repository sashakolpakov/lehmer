# Ordinary binary counts at natural prime sizes for the actual score minimizers

At width $`m`$, let $`G_m`$ be the least $`2^d L(P^{[m]})`$ over monic irreducible integer polynomials $`P`$ of degree $`d`$ with nontorsion unit roots. Here $`L`$ is the sum of absolute coefficients, and $`P^{[m]}`$ has the $`m`$th powers of the roots of $`P`$ as its roots, with multiplicity. Write $`\gamma_m=m^{-1}\ln G_m`$, $`H(P)=\sum_{P(z)=0}\ln^+|z|`$, and $`H_*=\inf_P H(P)`$. For a root $`\alpha`$ or a residue $`x`$ let $`Y_m`$ count the distinct sums of subsets of its powers from exponent zero through $`m-1`$. Equal values partition the $`2^m`$ binary words.

Put $`X=2^{m-1}`$. Every rational prime $`X<p\le 2X`$ has natural binary width $`\lceil\log_2 p\rceil=m`$ for $`m\ge3`$. Call $`[2^j,2^{j+1})`$ a width interval, and define the lower logarithmic density of a set $`S`$ of interval indices as $`\liminf_{J\to\infty}(\ln J)^{-1}\sum_{j\le J,\,j\in S}1/j`$.

**Theorem.** Outside a set of indices $`j`$ with finite harmonic sum, the following holds uniformly at every width $`m`$ in the interval. For each polynomial $`P`$ attaining $`G_m`$ and any root $`\alpha`$, there are $`X^{1-o(1)}`$ distinct rational primes $`X<p\le 2X`$ at which some reduction $`x`$ of $`\alpha`$ has order at least $`p^{1/2-o(1)}`$. At all these marked reductions the entire binary partition at width $`m`$ agrees with that at $`\alpha`$, and

~~~math
 \frac{\ln Y_m(x)}m\le\gamma_m+o(1).
 \tag{1}
~~~

If $`H_*=0`$, there is a set of indices of lower logarithmic density at least $`1/10`$ with a relative bound. For all sufficiently large $`j`$ in this set, every $`2^j\le m<2^{j+1}`$ and every minimizing $`P`$, there are at least $`X\exp(-C m\gamma_m)`$ distinct rational primes in the same range at which the partition agrees and

~~~math
 \mathop{\mathrm{ord}}_p(x)\ge\sqrt p\,e^{-C m\gamma_m},
 \qquad \frac{\ln Y_m(x)}m\le(11+o(1))\gamma_m .
 \tag{2}
~~~

Here $`C`$ is absolute. Both conclusions apply to every prime width in each of the indicated intervals. The primes witnessing a conclusion may depend on the width and on the chosen polynomial. The density in (2) concerns the indices $`j`$. The witness lower bounds allow a vanishing proportion of the rational primes in an individual interval $`(X,2X]`$.

## Controlling every minimizing degree throughout an interval

Write $`d_m`$ for the greatest degree attaining $`G_m`$. The coefficient one-norm lies between $`e^{mH(P)}`$ and $`2^d e^{mH(P)}`$, by Jensen's formula and coefficient convolution. Consequently $`\gamma_m\to H_*`$ by comparison with each fixed polynomial. The fixed degree-ten competitor of measure below 1.1763 gives $`H_*<\ln 2`$ and $`d_m\le m`$ eventually. For sufficiently large $`m`$, Voutier's bound gives $`\gamma_m\gg(\ln m)^{-3}`$ uniformly in the winners, using $`d_m\le m`$ and the positive lower bound in bounded degree. [Score inequalities, benchmark and Voutier bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

Evaluate a degree-$`d_m`$ winner at $`n\ge4m`$. With $`b=\ln 2`$, the two norm bounds give

~~~math
 \gamma_m-\gamma_n\ge b d_m(1/m-2/n)\ge b d_m/(2m).
 \tag{3}
~~~

Choose one $`w_j`$ in each interval to maximize $`d_m\ln m/m`$ there. Since $`w_{j+3}\ge4w_j`$ and $`\ln w_j\le(j+1)b`$, the sum of $`\max_m(d_m\ln m/m)/(j+1)`$ over $`j`$ converges by (3), telescoping separately in the three residue classes modulo three. There is a set $`E`$ with $`\sum_{j\in E}1/j<\infty`$ outside which the maxima tend to zero. To see this, denote the maximum by $`a_j`$, put $`s_j=\sum_{i\ge j}a_i/(i+1)`$, and take $`E=\{j:a_j>\sqrt{s_j}\}`$. The summability follows from $`(s_j-s_{j+1})/\sqrt{s_j}\le2(\sqrt{s_j}-\sqrt{s_{j+1}})`$ wherever $`s_j>0`$.

For the relative estimate instead choose $`w_j`$ maximizing $`R_m=d_m\ln m/(m\gamma_m)`$. Positivity of the scores and (3) give

~~~math
 \frac{R_{w_j}}{j+1}
 \le 2\frac{\gamma_{w_j}-\gamma_{w_{j+3}}}{\gamma_{w_j}}
 \le 2\ln\frac{\gamma_{w_j}}{\gamma_{w_{j+3}}}.
~~~

Summing for $`1\le j\le J`$ leaves three final logarithms. Each $`\ln(1/\gamma_{w_i})`$ is at most $`3\ln J+O(1)`$ for $`i=J+1,J+2,J+3`$ by Voutier's bound. Thus the sum on the left is at most $`18\ln J+O(1)`$. The indices with $`R_{w_j}\le K`$ have lower logarithmic density at least $`1-18/K`$ for every fixed $`K>18`$. Take $`K=20`$. In these intervals every minimizing degree $`d`$ satisfies $`d\ln m/m\le20\gamma_m`$.

## Counting prime ideals while allowing an exceptional real zero

The following estimate applies to any sequence of winners with $`d\ln m=o(m)`$. This condition holds uniformly on the intervals used in (1), and on those used in (2) when $`H_*=0`$. Set $`K_0=\mathbb Q(\alpha)`$ and $`A=(d+1)\ln(2m)`$. Then $`A=o(m)`$. Hadamard's inequality on the conjugate Vandermonde gives $`D=|\mathrm{disc}(K_0)|\le d^d\exp((2d-2)H(P))`$. In particular $`\ln(Dd^d)=O(A)`$.

Apply Thorner and Zaman's Theorem 1.1 to the trivial Galois extension $`K_0/K_0`$, which counts prime ideals of $`K_0`$. We have $`d\ge2`$. At $`u=X,2X`$, the count is $`F(u)(1+O(\delta(u)))`$, where $`F(u)=\mathrm{Li}(u)-\theta\mathrm{Li}(u^\beta)`$, with the second term omitted in the absence of an exceptional zero. Their relative error and Stark's bound, with absolute constants, give

~~~math
 \delta(u)\ll
  e^{-c\ln u/\ln(Dd^d)}+e^{-c\sqrt{\ln u/d}}=o(1),
 \qquad (1-\beta)^{-1}\ll d^d\ln D+D^{1/d}.
~~~

The stated range $`u\ge(Dd^d)^{c_2}`$ holds eventually. [Thorner and Zaman, Theorem 1.1 and equation (1.4)](https://arxiv.org/pdf/1803.02823#page=2)

Here the increment $`F(2X)-F(X)`$ dominates a fixed positive multiple of $`F(2X)+F(X)`$ uniformly. In the case $`\theta=1`$, write $`v=1-\beta`$. The derivative $`(1-u^{-v})/\ln u`$ on $`[X,2X]`$ is comparable to $`\min(1,v\ln X)/\ln X`$. Moreover $`F(2X)\ll (X/\ln X)\min(1,v\ln X)`$, by integrating the bounds $`F'(u)\le v`$ and $`F'(u)\le 1/\ln u`$ from $`4`$ and using $`F(4)=O(v)`$ for $`\beta\ge 1/2`$. A zero bounded away from one, the other sign, or the absence of a zero gives the claim directly. Stark's estimate absorbs the worst possible small value of $`v`$. Hence for an absolute $`C_0`$ there are at least $`X e^{-C_0 A}`$ prime ideals of norms in $`(X,2X]`$, after allowing for the $`\ln X`$ denominator.

At most $`d\sqrt{2X}`$ of these ideals have residue degree at least two. For $`T=\lfloor\sqrt{2X}\exp(-C_1 A)\rfloor`$, any remaining ideal at which the reduction of $`\alpha`$ has multiplicative order at most $`T`$ divides the product of the nonzero algebraic integers $`\alpha^i-1`$ for $`1\le i\le T`$. Summing log norms of factors, counting prime ideals with their norm, bounds the number removed by

~~~math
 \frac{Td\ln2+H(P)T(T+1)/2}{\ln X}.
~~~

Take an absolute $`C_1>C_0+2`$. Since $`A=o(m)`$ these two exclusions together cost $`o(Xe^{-C_0 A})`$. At most $`d`$ remaining degree-one ideals lie over each rational prime. Enlarging an absolute $`C_2`$ yields at least $`X e^{-C_2 A}`$ rational primes, each with a reduction of order at least $`\sqrt p\exp(-C_2 A)`$.

## Preserving every binary collision at the natural width

If two words differ at $`\alpha`$, their difference is $`B(\alpha)\ne0`$ for a polynomial of degree at most $`m-1`$ with coefficients in $`\{-1,0,1\}`$. Its nonzero absolute norm is at most $`m^d e^{(m-1)H(P)}`$. Its logarithm is at most $`d\ln m+(m-1)\gamma_m<m\ln 2-\ln 2=\ln X`$ for all sufficiently large widths under consideration, since $`d\ln m=o(m)`$ and $`H_*<\ln 2`$. No prime above $`p>X`$ can divide this difference. Equalities at $`\alpha`$ descend under every reduction, proving equality of the partitions.

The power-basis zonotope estimate gives

~~~math
 \frac{\ln Y_m(\alpha)}m
 \le H(P)+\frac d m
   \left(\ln2+\tfrac12\ln(em/d)+\tfrac12\ln m\right).
~~~

Indeed the volume bound is $`2^d\binom md^{1/2}m^{d/2} e^{(m-1)H(P)}/\sqrt{|\mathrm{disc}(P)|}`$ for $`Y_m`$. The absolute integral discriminant is at least one. This proves (1). [Zonotope volume in the power basis](discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis)

For (2), when $`d\le m/(\ln m)^6`$, the excess above $`H(P)`$ is $`O((\ln m)^{-5})=o(\gamma_m)`$. Otherwise $`\ln(em/d)=O(\ln\ln m)`$, so the excess is at most $`(1/2+o(1))d\ln m/m\le(10+o(1))\gamma_m`$. Since $`H(P)\le\gamma_m`$, this gives the claimed factor 11. The same degree bound and $`m\gamma_m\gg m/(\ln m)^3`$ give $`A=O(m\gamma_m)`$ uniformly. More generally the factor is $`1+K/2+o(1)`$ on a set of indices of lower logarithmic density at least $`1-18/K`$.

## A square-root order bound or a real zero of the winning field

The same argument retains a stronger order bound when the prime ideal count suffers little loss from an exceptional zero. Put $`s=1`$ unless a real zero enters $`F`$ with the subtractive sign. In that case put $`s=\min(1,(1-\beta)\ln X)`$. Uniformly for the winners with $`d\ln m=o(m)`$ above, at least

~~~math
 c_1\frac{sX}{d\ln X}
~~~

distinct rational primes in $`(X,2X]`$ have a reduction preserving the partition with order at least $`c_2\sqrt{ps/H(P)}`$, for absolute $`c_1,c_2>0`$.

Indeed the dyadic increment and relative-error estimate give at least $`c_0sX/\ln X`$ ideals for an absolute $`c_0>0`$. Stark's bound gives $`s\ge\exp(-O(A))=X^{-o(1)}`$. Voutier's bound applied to each winning polynomial itself gives $`H(P)\gg(\ln m)^{-3}`$. Take $`T=\lfloor c\sqrt{Xs/H(P)}\rfloor`$ in the norm-product sieve, with $`c>0`$ small compared with $`\sqrt{c_0}`$. The quadratic term costs at most $`c_0sX/(4\ln X)`$ eventually. The linear term and the ideals of higher residue degree together cost at most $`\sqrt X`$ times a fixed power of $`m`$, which is $`o(sX/\ln X)`$. Dividing by $`d`$ proves the assertion.

In particular if $`H_*=0`$, then $`H(P)\to0`$ uniformly in the winners. For every sufficiently large width covered by (1) or (2), each winner satisfies at least one of the following.

- At least $`c_3H(P)X/(d\ln X)`$ rational primes in $`(X,2X]`$ have an exact partition witness of order strictly above $`\sqrt p`$.
- The Dedekind zeta function of the winning field has a real zero $`\beta`$ with $`1-\beta\le C_3 H(P)/m`$.

Indeed if $`s\ge4H(P)/c_2^2`$ the first alternative follows. Otherwise $`s<1`$ eventually and its definition proves the second. In the absence of an exceptional zero the count is $`\gg X/(d\ln X)`$ and the order is $`\gg\sqrt{p/H(P)}`$. All these reductions obey the same support bound as the minimizing root.

## A lower bound to seek using only finite groups

Fix $`0<\epsilon<1/2`$. For each $`X<p\le 2X`$ first take the minimum of $`m^{-1}\ln Y_m(x)`$ over the residues of order at least $`p^{1/2-\epsilon}`$. Let $`Q_{m,\epsilon}`$ denote the $`\lceil X^{1-\epsilon}\rceil`$th smallest of the resulting values, ordered with one entry per rational prime. There are enough primes for all sufficiently large $`m`$ by the prime number theorem, and a generator always passes the order cutoff. Equation (1) gives $`Q_{m,\epsilon}\le\gamma_m+o(1)`$ outside the stated exceptional set of width intervals. If $`H_*=0`$, (2) gives $`Q_{m,\epsilon}\le(11+o(1))\gamma_m`$ throughout the second set of intervals, since $`X e^{-C m\gamma_m}>X^{1-\epsilon}`$ and $`\sqrt p e^{-C m\gamma_m}>p^{1/2-\epsilon}`$ eventually. In each case the bound holds in particular at an unbounded sequence of prime widths by Bertrand's postulate.

For the qualitative implication alone, a fixed-source argument allows any unbounded sequence of widths. Fix one unit of log measure $`H`$. Its width-$`m`$ support rate is at most $`H+o(1)`$ by the fixed-field lattice bound. Reduction can only decrease the support. A positive proportion of primes in every large dyad have a root of this fixed polynomial, and removing reductions of order below $`p^{1/2-\epsilon}`$ costs $`o(X/\ln X)`$ primes by the norm-product argument. Taking first the limit in $`m`$ and then the infimum over fixed sources gives $`\limsup_m Q_{m,\epsilon}\le H_*`$. Conversely a positive Mahler gap implies a positive lower limit for $`Q_{m,\epsilon}`$ by the published finite-field equivalence. Use its exceptional-prime bound with exponent strictly below $`1-\epsilon`$. The order cutoff dominates its required polylogarithmic order. Thus even a positive upper limit of these quantiles on any prescribed unbounded set of widths suffices. The additional content of (1) and (2) is that the witnesses can come from each actual width-dependent minimizing polynomial and preserve its complete partition, with the relative comparison in (2). The positive quantile estimate remains open. [Finite-field theorem and fixed-source sieve](https://arxiv.org/pdf/1810.13363#page=3)
