# An exact modular approximation threshold for the first-drop selector

The generating function that marks the surviving widths has an exact modular benchmark. In the normalization below, its distance from congruence modular forms of arbitrary level is zero when the benchmark persists and exactly 12 after any first drop. Improving the midpoint approximation at the first coefficient alone suffices if one retains its non-strict error bound at arbitrarily large primes in the progression attached to the model.

Let $`G_j=\min_P 2^{\deg P}\|P^{[j]}\|_1`$, over minimal polynomials of nontorsion algebraic units. The roots of $`P^{[j]}`$ are the $`j`$th powers of the roots, with multiplicity, and the norm sums absolute coefficients. Put

~~~math
 S=\{m\ge1:(G_{64m^6}/1024)\bmod 2=1\},\qquad
 V=q^{-30}\prod_{m\in S}(1-q^m)^{24},\qquad q=e^{2\pi iz}.
~~~

The seed ensures $`1\in S`$. The arithmetic dichotomy says that $`S`$ comprises every positive index prime to 31 if the degree-ten Lehmer polynomial has the smallest measure among nontorsion units. If any smaller measure exists, $`S`$ is a finite subset of the same allowed indices. The first case gives $`V=V_0=\Delta(z)/\Delta(31z)`$, where $`\Delta=\eta^{24}`$. [Seed and arithmetic dichotomy](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval) · [Level-31 product](the-size-of-the-first-omission-at-the-two-types-of-level-31-cusps.md) · [Discriminant product](https://dlmf.nist.gov/27.14)

Use $`B_n(A)=[q^n]\,qA'/A`$ for $`n\ge1`$, $`\sigma(n)=\sum_{d\mid n}d`$, and define

~~~math
 \mathcal D(V,F)=\sup_{n\ge1}\frac{|B_n(V)-B_n(F)|}{\sigma(n)}.
~~~

The models $`F`$ are nonzero scalar meromorphic forms on congruence subgroups, meromorphic at the cusps, of integral or half-integral weight with finite-order multiplier and integral frequencies after the leading power of $`q`$. Complex coefficients are allowed. This distance ignores the leading constant and power.

## The sharp approximation

In the finite case $`\min_F\mathcal D(V,F)=12`$. In fact the same weight-zero form gives the unconditional upper bound on both branches,

~~~math
 F_0=\left(\frac{\eta(z)}{\eta(31z)}\right)^{12},\qquad
 \mathcal D(V,F_0)=12.
~~~

Its Euler exponents are 12 on the allowed indices, where those of $`V`$ are zero or 24. The logarithmic derivative takes a sum with divisor weights, bounding each coefficient error by $`12\sigma(n)`$. Equality occurs at one.

For the lower bound, any model of finite error has no zero or pole in the upper half-plane. Indeed $`|B_n(V)|\le24\sigma(n)`$ and finite error gives polynomial growth for the logarithmic derivative of the model. Its series therefore extends over the open disk after removing the constant term. For such a form there is an integer $`L`$ such that $`B_p(F)=(p+1)B_1(F)`$ for every prime $`p\equiv1\bmod L`$. This follows by clearing the weight with the discriminant and taking a power of the resulting modular unit to express it as a product of Siegel units. The two divisors of an unramified prime give the factor $`p+1`$ on this progression. [Prime coefficient identity](how-close-the-winning-degree-partition-product-can-be-to-a-modular-form.md#the-prime-coefficient-of-a-modular-model) · [Siegel-unit decomposition, Theorem 6.2](https://arxiv.org/pdf/q-alg/9704004#page=20)

At one the target coefficient is $`-24`$. Once $`p>\max S`$, the target has $`B_p(V)=-24`$ too, so its normalized value tends to zero as $`p`$ grows. The model's normalized value on its prime progression equals $`B_1(F)`$. Its maximum error must therefore cover the two distances from this one complex number to $`-24`$ and to zero. This gives the lower bound 12. The only possible first coefficient for a minimizer on this branch is $`B_1(F)=-12`$. Requiring exact agreement at one instead gives best error 24, attained by $`V_0`$. The full branch has error zero with $`V_0`$. With the fourth-power convention for the Euler factors all these errors divide by six.

## Improving one coefficient

Suppose a model with no zeros or poles in the upper half-plane gives $`|B_1(V)-B_1(F)|\le12-\epsilon`$ for some $`\epsilon>0`$. Then $`|B_1(F)|\ge12+\epsilon`$. At any prime $`p\equiv1\bmod L`$ with $`p+1>24/\epsilon`$, we have the arithmetic implication

~~~math
       |B_p(V)-B_p(F)|\le12(p+1)\quad\Longrightarrow\quad p\in S .
~~~

Indeed an omitted prime has normalized target coefficient $`-24/(p+1)`$, which is too small in modulus. Infinitely many qualifying primes would make $`S`$ infinite and exclude the first drop. A form with the midpoint bound at every index and strict improvement at one would in particular suffice. The attaining midpoint itself has $`B_1=-12`$ and saturates the constraint at one.

There is an identical result for a positive gap at any fixed $`1<\lambda\le2`$. Set $`S_\lambda=\{m\text{ odd}:G_m\ge\lambda^m\}`$ and $`V_\lambda=q^{-1}\prod_{m\in S_\lambda}(1-q^m)^{24}`$. The seed survives since $`G_1=12`$. If all measures are at least $`\lambda`$, the product is $`\Delta(z)/\Delta(2z)`$. A smaller measure makes $`S_\lambda`$ finite. The minimum error is respectively zero and 12, now with midpoint $`(\eta(z)/\eta(2z))^{12}`$. Thus the same improvement at the first coefficient and non-strict bounds along arbitrarily large primes would prove a uniform gap for that $`\lambda`$. The required simultaneous estimate on the actual minimizing scores remains open. [Odd-index threshold dichotomy](fricke-averages-at-prime-orders-and-a-concavity-test-for-a-positive-gap.md#proof)

## Direct approximation by weight-two cusp forms

Measure the error between $`B_n(V)`$ and the Fourier coefficients $`[q^n]G`$ of weight-two cusp forms on varying congruence subgroups, using the same divisor normalization at positive integral frequencies. The infimum is **24 on the full branch and zero on the finite branch**. These values already hold for forms of trivial character on $`\Gamma_0(N)`$ of varying level.

In fact the closure of these cusp coefficient sequences in the normalized supremum norm consists exactly of sequences $`b`$ with $`b_n/\sigma(n)\to0`$. Every fixed weight-two cusp form on a congruence subgroup, with trivial transformation multiplier on a principal subgroup $`\Gamma(N)`$ and integral frequencies, has coefficients $`O_{G,\epsilon}(n^{1/2+\epsilon})`$. Indeed $`G(Nz)`$ is cuspidal on $`\Gamma_1(N^2)`$ by conjugation, and the decomposition into newforms and their dilations and the weight-two Deligne bound give the estimate. [Hecke newform coefficient bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa9242.pdf#page=4)

For density take the normalized level-11 newform $`f=\sum_{k\ge1}c_k q^k`$, with $`c_1=1`$ and $`|c_k|\le\tau(k)\sqrt{k}`$, where $`\tau(k)`$ counts divisors. For $`V_h f(z)=f(hz)`$ put

~~~math
 f_M=\prod_{\ell\le M,\ \ell\ {\rm prime}}
        (1-c_\ell V_\ell+\chi(\ell)\ell V_{\ell^2})f,
~~~

where $`\chi`$ is the principal character modulo 11. The Hecke recurrence and multiplicativity leave precisely the coefficients with index coprime to all primes up to $`M`$, retaining $`q`$ and eliminating every index from two through $`M`$. Each summand is a dilation of $`f`$, hence is cuspidal with trivial character on $`\Gamma_0`$ of a common multiple of the dilation levels. [Level-11 normalized newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/)

Choose a cutoff $`J`$ and then $`M>J`$. The cusp form $`\sum_{j\le J}b_j f_M(jz)`$ matches $`b_1,\ldots,b_J`$ exactly. At all larger indices its normalized coefficients are bounded by

~~~math
          \left(\sum_{j\le J}\frac{|b_j|}{j}\right)
                        \sup_{k>M}\frac{\tau(k)}{\sqrt{k}} .
~~~

Indeed a contributing term has index $`jk`$ with $`k>M`$ and $`\sigma(jk)\ge jk`$. For fixed $`J`$ this bound tends to zero as $`M\to\infty`$. Choosing $`J`$ first to make the target tail small proves density.

The distance of any bounded normalized sequence to this closure equals $`\limsup_{n\to\infty}|b_n|/\sigma(n)`$. On the full branch $`|B_n(V)|/\sigma(n)=24`$ at every $`n`$ prime to 31 and is at most 24 everywhere. On the finite branch $`|B_n(V)|\le24\sum_{d\in S}d`$ while $`\sigma(n)\ge n`$. This proves both distances. The same proof applies to the odd-index selector with 31 replaced by two.

Allowing all holomorphic weight-two forms of varying level gives additive infimum zero on both branches. On the full branch the logarithmic derivative of the discriminant quotient is itself weight-two Eisenstein. On the finite branch the cusp forms above already approximate its positive coefficients arbitrarily closely. The prime coefficient identity for logarithmic derivatives of modular products supplies the extra restriction in the threshold 12. [Eisenstein series of the full selector](../2026-12-15/how-close-the-first-drop-series-is-to-a-level-31-modular-form.md) · [Distance for the original partition product](the-exact-modular-approximation-error-for-the-winning-degree-partition-product.md)
