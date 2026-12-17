# How close the winning-degree partition product can be to a modular form

Let $`d_n`$ be the least degree attaining the minimum of $`2^{\deg P}\lVert P^{[n]}\rVert_1`$ over minimal polynomials of nontorsion algebraic units. The roots of $`P^{[n]}`$ are the $`n`$th powers of the roots of $`P`$, counting multiplicities. The norm sums absolute coefficients. Write $`d_{D,n}`$ for the least winning degree when only degrees at most $`D`$ are allowed. Form the partition products

~~~math
 \Pi(q)=\prod_{n\ge1}(1-q^n)^{-d_n},\qquad
 \Pi_D(q)=\prod_{n\ge1}(1-q^n)^{-d_{D,n}},\qquad R=\Pi/\Pi_{20}.
~~~

The benchmark $`\tau`$ is the Mahler measure of $`T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$. The first dyadic drop starting at width 64 exists exactly when some nontorsion unit has measure below $`\tau`$. The unmodified $`\Pi`$ already has an obstruction to exact congruence modularity. The quotient $`R`$ removes the early winning degrees without a cutoff in the width. [Dyadic equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent) · [Earlier obstruction for the raw product](../2026-12-16/a-modular-coordinate-for-the-winning-degree-partition-product.md#the-arithmetic-input-and-the-uncorrected-product)

For a normalized expansion $`F=q^\beta(1+O(q))`$, use $`B_n(F)=[q^n]\,qF'/F`$ for $`n\ge1`$ and define

~~~math
 {\cal D}(R,F)=\sup_{n\ge1}\frac{|B_n(R)-B_n(F)|}{\sigma_1(n)},
 \qquad \sigma_1(n)=\sum_{j\mid n}j .
~~~

Allow all nonzero scalar meromorphic forms $`F`$ on congruence subgroups, meromorphic at the cusps, of integral or half-integral weight with finite-order multiplier, whose expansions have integral frequencies after the leading power of $`q=e^{2\pi iz}`$ is removed. The coefficients may be complex. Neither the leading coefficient nor the leading power affects this error.

**Theorem.** If the benchmark persists, $`R=1`$ identically. After a first drop every such $`F`$ satisfies

~~~math
 {\cal D}(R,F)\ge23,\qquad
 B_1(F)=0\ \Longrightarrow\ {\cal D}(R,F)\ge46 .
~~~

A single model with error strictly below 23 would exclude the first drop, with no bound required on level or weight. At any fixed $`D\ge2`$, even a finite error for $`\Pi/\Pi_D`$ implies attainment of a positive minimum Mahler measure. The uniform approximation needed to decide the drop remains open.

## What changes in the Euler factors

Write $`a_n=d_n-d_{20,n}`$. An unrestricted least-degree winner of degree at most 20 wins also at the cutoff. Otherwise $`d_n>20`$. Thus $`a_n\ge0`$ for every $`n`$. At width one $`T^2-T-1`$ has score 12, every allowed polynomial has degree at least two, and every allowed coefficient norm is at least three. A binomial with leading and constant coefficients of modulus one has only roots of unity. Hence $`d_1=d_{20,1}=2`$ and $`a_1=0`$.

A polynomial of degree $`d`$ and measure $`M`$ has score between $`2^dM^n`$ and $`4^dM^n`$, by the bound of Mahler measure by the coefficient norm and by multiplying the norms of the linear factors. If all measures are at least $`\tau`$, every degree greater than 20 has score greater than the benchmark upper bound $`4^{10}\tau^n`$. Thus $`a_n=0`$ at every width in this case.

If one fixed polynomial has measure $`\mu<\tau`$, its score is eventually below $`\tau^n`$. Every sufficiently late unrestricted winner then has measure below $`\tau`$ and degree at least 56 by the published low-degree bound. This already gives $`a_n\ge36`$. To sharpen it, use the ordinary-width comparison through degree 19, which gives least winning degree ten there for every $`n\ge4096`$. Every degree-20 candidate has measure at least $`\tau`$ by the same published bound and hence score at least $`2^{20}\tau^n`$. It cannot improve the cutoff or change the least degree in a tie. Therefore $`d_{20,n}=10`$ for $`n\ge4096`$ and $`a_n\ge46`$ eventually after a drop. [Mossinghoff, Rhin and Wu, Theorem 1](https://doi.org/10.1080/10586458.2008.10128872) · [Ordinary-width comparison through degree 19](../2026-12-16/the-partition-product-of-the-least-winning-degrees.md)

The obstruction for $`\Pi`$ can already be seen by width 16. A nontorsion quadratic unit has measure at least $`\phi=(1+\sqrt5)/2`$ by the quadratic formula for constant term $`+1`$ or $`-1`$. The polynomial $`T^3-T-1`$ has one real root $`1<\rho<4/3`$ and a nonreal pair of modulus $`\rho^{-1/2}`$, so its measure is $`\rho`$. Since $`\phi/\rho>6/5`$ and $`(6/5)^4>2`$, its score is at most $`64\rho^n<4\phi^n`$ for $`n\ge16`$. Thus the initial degree two never occurs at those widths.

In particular the denominator of $`R`$ is known exactly up to finitely many Euler factors, independently of the drop. With $`\eta`$ the Dedekind eta function and $`q=e^{2\pi iz}`$, the degree-20 comparison gives

~~~math
 \Pi_{20}(q)=q^{10/24}\eta(z)^{-10}
                 \prod_{1\le n<4096}(1-q^n)^{10-d_{20,n}} .
~~~

The product on the right of the eta power is a finite rational function. Thus the comparison separates an explicit eta power and initial factors from the effect of all higher degrees. [Dedekind eta product](https://dlmf.nist.gov/27.14)

## The prime coefficient of a modular model

For a model $`F`$ without zeros or poles in the upper half-plane there is an integer $`L\ge1`$ such that at all primes $`p\equiv1\pmod L`$,

~~~math
                         B_p(F)=(p+1)B_1(F).                            \tag{1}
~~~

For rational Fourier coefficients this follows from periodicity of the Euler exponents of a modular unit, after adjustment for the weight by a power of $`\Delta`$. For complex coefficients there is a direct proof. Raise $`F`$ to a power $`s`$ clearing the multiplier and making $`sk/12`$ integral, where $`k`$ is the weight. Then $`F^s/\Delta^{sk/12}`$ is a modular unit on some principal congruence subgroup $`\Gamma(L)`$. A positive integral power of it is a constant times a product of Siegel units at level $`L`$. [Eholzer and Skoruppa, formula (2) and Theorem 6.2](https://arxiv.org/pdf/q-alg/9704004#page=20) · [Modular discriminant](https://dlmf.nist.gov/27.14)

In the variable $`v=q^{1/L}`$, each such unit is, up to its leading monomial, a product of factors $`1-\zeta_L^b v^h`$ with $`h`$ in prescribed residue classes modulo $`L`$, raised to integer powers. Expanding $`v\,d\log/dv`$ shows its positive coefficient at $`j`$ has the form $`\sum_{h\mid j}h C(h,j/h)`$, with $`C`$ periodic modulo $`L`$ in both arguments. The same formula holds for the product. If $`p\equiv1\pmod L`$ and $`p\nmid j`$, split the divisors of $`jp`$ into $`h`$ and $`ph`$ for $`h\mid j`$. Periodicity makes the coefficient at $`jp`$ exactly $`p+1`$ times that at $`j`$. Take $`j=L`$, so the coefficients in $`v`$ are $`L`$ times the corresponding logarithmic-derivative coefficients in $`q`$ at one and at $`p`$. The same identity holds for $`\Delta`$ since its positive coefficients in the logarithmic derivative are $`-24\sigma_1(n)`$. Undoing the powers proves (1).

This also explains the obstruction for $`q^\beta\Pi^s`$ for any $`s\ne0`$, using the analytic logarithm of $`\Pi`$ in the disk. Its coefficients in the logarithmic derivative at one and at $`p`$ are $`s d_1`$ and $`s(d_1+p d_p)`$. The prime law would require $`d_p=d_1`$ for arbitrarily large primes, contrary to the width-16 comparison.

## Separation in coefficient error

Finite error itself ensures that (1) applies. Comparison with a fixed polynomial gives $`d_n=O(n)`$, so the partition products converge without zeros in $`|q|<1`$ and $`B_n(R)=O(n\sigma_1(n))`$. Finite error gives the same polynomial growth for $`B_n(F)`$. Thus the series for the logarithmic derivative of $`F`$ converges throughout the disk after removal of its constant term. A zero or pole in the upper half-plane would give a pole of that derivative, contradicting analytic continuation.

Now $`B_1(R)=a_1=0`$ and $`B_p(R)=a_1+p a_p=p a_p`$. After a drop $`a_p\ge46`$ at every sufficiently large prime. By (1) and the infinitude of primes $`p\equiv1\pmod L`$, the errors at index one and on this progression give respectively

~~~math
 {\cal D}(R,F)\ge |B_1(F)|,\qquad
 {\cal D}(R,F)\ge46-|B_1(F)|.
~~~

Taking their maximum proves the stated bounds. They apply to each fixed model even when there is no common level for the family. The test concerns all coefficients of one model. Any finite prefix can agree before a later drop.

Finally, for every fixed $`D\ge2`$ a finite-error model for $`R_D=\Pi/\Pi_D`$ exists **if and only if** the infimum of nontorsion unit measures is attained. If an attaining unit has degree $`e`$, the score bounds give $`d_n\le2e`$ at all widths, so the constant form has finite error. Conversely, at the primes in (1), use $`B_p(R_D)=p(d_p-d_{D,p})`$ and finite error to deduce $`d_p=O(1)`$ along that progression. A winner $`P_p`$ there has measure at most $`4^{\deg Q/p}M(Q)`$ for every fixed competitor $`Q`$. The winners have bounded degree and measure, hence belong to a finite coefficient box. One recurs on an unbounded prime subsequence. Passing to the limit for each $`Q`$ proves attainment, which implies a positive gap by Kronecker's theorem.
