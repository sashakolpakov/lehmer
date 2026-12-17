# The Fricke correlation of the cusp form from the score threshold

Fix $`1<t\le2`$. For the minimal polynomial $`P`$ of a nontorsion algebraic unit, $`P^{[m]}`$ has the $`m`$th powers of its roots, with multiplicity. Define

~~~math
 G_m=\min_P 2^{\deg P}\lVert P^{[m]}\rVert_1,\quad
 c_m=\mathbf{1}_{G_m\ge t^m},\quad D_t=\{m:c_m=1,\ c_{2m}=0\}.
~~~

The norm sums the absolute coefficients. With $`q=e^{2\pi iz}`$ and $`\Delta(z)=q\prod_{j\ge1}(1-q^j)^{24}`$, the following generating function is a genuine weight-twelve cusp form for every outcome of the minimization.

~~~math
 F_t(z)=\Delta(z)+\sum_{m\in D_t}\Delta(mz).
~~~

Let $`L=L(t)`$ be its least level on $`\Gamma_0(L)`$ with trivial character. Let $`W_L`$ act by Fricke inversion $`z\mapsto-1/(Lz)`$ in weight twelve, and use the Petersson inner product at level $`L`$. Define

~~~math
 C(t)=\frac{\langle F_t,F_t|W_L\rangle_L}{\langle F_t,F_t\rangle_L}.
~~~

**Theorem.** If every nontorsion unit has Mahler measure at least $`t`$, then $`L=1`$ and $`C(t)=1`$. If some unit has measure below $`t`$, then $`|C(t)|<1/6`$. In the latter case let $`M`$ be the first width with $`G_M<t^M`$. For any fixed $`0<c<1/2-1/(2e)`$, uniformly for all sufficiently large $`M`$,

~~~math
         \sqrt L\,|C(t)|\ll\exp\!\left(-c\,\frac{M}{\log M}\right).       \tag{1}
~~~

At that same level, $`\lVert F_t-\Delta\rVert_L/\lVert\Delta\rVert_L=O(M^{-5})`$.

Consequently, as $`t\downarrow1`$, the limit of $`\sqrt{L(t)}\,|C(t)|`$ is **one** if a uniform positive gap exists and **zero** otherwise. An independent positive lower bound along any sequence $`t_j\downarrow1`$ would prove the gap. At the degree-ten benchmark $`t=M(P_0)`$, a lower bound $`|C(t)|\ge1/6`$ would exclude every first drop. Both lower bounds for the actual scores remain open. The comparison uses the least level. [Equivalence with the first dyadic score drop](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Cusp form from the benchmark parity bits](the-least-level-of-the-discriminant-sum-from-doubling-the-score-index.md)

## Which levels occur

Writing $`d=\deg P`$, comparison with Mahler measure and multiplication of the norms of the linear factors give

~~~math
 2^d M(P)^m\le 2^d\lVert P^{[m]}\rVert_1\le 4^d M(P)^m .
~~~

Thus every bit is one if all measures are at least $`t`$. A fixed polynomial of smaller measure forces all sufficiently large bits to vanish. The minimum exists at each width since the scores are positive integers.

At a first omission $`M`$ take a polynomial attaining $`G_M`$. Then $`M(\log t-\log M(P))>d\log2`$. Testing that same polynomial gives $`G_k<t^k`$ at all $`k\ge2M`$. Every $`m<M`$ starts a chain $`m,2m,4m,\ldots`$ whose first omission follows an index in $`D_t`$. Hence every $`m<M`$ divides an element of $`D_t`$, and every element of $`D_t`$ lies in $`[M/2,2M)`$. Also $`G_m\ge12`$ since $`d\ge2`$ and a monic unit polynomial of norm two is a binomial with torsion roots. In particular $`1,2,3`$ survive, $`1\notin D_t`$ and $`M\ge4`$.

The least level is $`\mathop{\mathrm{lcm}}D_t`$, with empty lcm one. Each dilation is modular on this level. For minimality, if $`N`$ is any level, the transform at cusp zero, $`\Delta(z)+\sum_{m\in D_t}m^{-12}\Delta(z/m)`$, has period $`N`$. Its smallest positive frequency is the reciprocal of the largest dilation index, with nonzero coefficient. This index divides $`N`$. Subtract its periodic summand and repeat. In particular, on a drop,

~~~math
 \mathop{\mathrm{lcm}}(1,\ldots,M-1)\mid L
 \mid\mathop{\mathrm{lcm}}(1,\ldots,2M-1),\qquad 6\mid L .
~~~

## Uniform separation under Fricke inversion

Normalize Petersson integrals by the index of the group in level one. For $`m\mid L`$, the vectors $`e_m=m^6\Delta(mz)`$ have the same norm as $`\Delta`$, and $`e_m|W_L=e_{L/m}`$. The normalized inner product of $`e_m,e_n`$ is $`\rho(mn/\gcd(m,n)^2)`$. The real function $`\rho`$ is multiplicative with $`\rho(1)=1`$. For $`a_p=\tau(p)/p^{11/2}`$, where $`\tau(p)`$ is the Fourier coefficient of $`\Delta`$, the prime-power oldform formula is

~~~math
 \rho(p^j)=\frac{p^{-j/2}}{1+1/p}
 \left(U_j(a_p/2)-p^{-1}U_{j-2}(a_p/2)\right)\qquad(j\ge1).
~~~

Here $`U_j`$ is the Chebyshev polynomial of the second kind and $`U_{-1}=0`$. Deligne's bound $`|a_p|\le2`$ and $`|U_j(a_p/2)|\le j+1`$ give $`|\rho(p^j)|\le(j+1)p^{-j/2}`$. Cauchy–Schwarz gives $`|\rho(n)|\le1`$. [Schulze-Pillot and Yenirce, Theorem 6 and the prime-power recurrence](https://arxiv.org/pdf/1602.01803#page=4) · [Discriminant newform data](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/1/12/a/a/)

For $`j\ge1`$ the recurrence is $`\rho(p^{j+1})=\tau(p)p^{-6}\rho(p^j)-p^{-1}\rho(p^{j-1})`$. At two the first two values are $`-1/4,-13/32`$. At three they are $`7/27,-533/2187`$. For each prime the sum of the absolute recurrence coefficients is less than one. Induction and multiplicativity give $`|\rho(L)|\le(13/32)(7/27)=91/864`$ whenever $`6\mid L`$.

Write $`F_t=\Delta+E`$ and put $`r=\sum_{m\ge2}m^{-6}<1/50`$, by summing the first two terms and integrating the tail. Thus $`\|E\|_L\le r\|\Delta\|_L`$. Restricting the sum to $`m\ge M/2`$ gives the claimed norm bound. Unitarity of $`W_L`$ now gives

~~~math
 |C(t)|\le\frac{91/864+2r+r^2}{(1-r)^2}<\frac16 .
~~~

At level one, $`\Delta|W_1=\Delta`$ gives the stated value.

## Saving beyond the square root of the level

For $`m,n\in\{1\}\cup D_t`$ put $`s=m(L/n)/\gcd(m,L/n)^2`$. This index divides $`L`$ and satisfies $`s\ge L/(mn)`$. In the numerator of $`C(t)`$, the corresponding term divided by $`\|\Delta\|_L^2`$ is $`(mn)^{-6}\rho(s)`$. The prime-power estimate already gives the uniform bound

~~~math
 |C(t)|\le \frac{\zeta(11/2)^2}{(1-r)^2}\,\frac{d(L)}{\sqrt L},
~~~

where $`d(L)`$ counts positive divisors. To gain a factor tending to zero, retain the actual eigenvalues at primes in $`(\sqrt{2M},M)`$. Every such prime occurs exactly once in $`L`$. Except for those dividing $`mn`$, each also occurs once in $`s`$ and contributes $`|a_p|/(1+1/p)`$ to $`|\rho(s)|\sqrt{s}`$. Primes in $`[M,2M)`$ may be absent, so bound their log contributions by $`\log^+|a_p|`$, with value zero when $`a_p=0`$. Smaller primes contribute at most $`O(\sqrt M\log\log(3M))`$ in total to the logarithm, since each prime exponent in $`L`$ is at most $`\log_2(2M)`$. No prime at or above $`2M`$ occurs.

Take $`f_K(x)=\max(\log|x|,-K)`$ with $`f_K(0)=-K`$. It bounds $`\log|a_p|`$ from above when evaluated at $`a_p`$. Omitting the primes dividing $`mn`$ from the mandatory-prime sum changes this upper bound by at most $`O_K(\log M)`$, uniformly in the pair. Sato–Tate for the level-one non-CM form $`\Delta`$ and the prime number theorem give

~~~math
 \log\big(|\rho(s)|\sqrt s\big)
 \le \left(\mathbb E f_K(X)+\mathbb E\log^+|X|+o_K(1)\right)
                                           \frac{M}{\log M}.
~~~

At $`\rho(s)=0`$ the left side is $`-\infty`$. Here $`X=2\cos\theta`$ and $`\theta`$ has density $`(2/\pi)\sin^2\theta`$ on $`[0,\pi]`$. Equidistribution applies to the two continuous test functions on the respective prime intervals. [Barnet-Lamb, Geraghty, Harris and Taylor, Sato–Tate for non-CM newforms](https://ems.press/journals/prims/articles/4468)

The beta integral gives $`\mathbb E|X|^u=2^u\Gamma((u+1)/2)/(\sqrt\pi\,\Gamma(2+u/2))`$ for $`u>-1`$. Differentiating at zero yields $`\mathbb E\log|X|=-1/2`$. Also $`\mathbb E X^2=1`$ and $`\log^+|x|\le x^2/(2e)`$. For the stated $`c`$, take a fixed $`K`$ large enough that the sum of the expectations is below $`-c`$. Summing the resulting pair bounds uses $`s^{-1/2}\le\sqrt{mn/L}`$ and $`\sum_{m\ge1}m^{-11/2}=\zeta(11/2)`$. This proves (1).

## Thresholds approaching one

If the infimum of the measures equals one, each $`t>1`$ has a first omission, and $`M>\log12/\log t`$ implies $`M\to\infty`$ as $`t\downarrow1`$. Equation (1) gives the scaled limit zero. If the infimum exceeds one, every sufficiently small threshold above one has $`F_t=\Delta`$, so the scaled limit is one.

There is also a test that uses no level factor in the proposed lower bound. The scores $`G_m`$ tend to infinity unconditionally. Otherwise, along an unbounded sequence of widths the minimizing degrees would be bounded by the factor $`2^d`$, and their measures would tend to one by the score lower bound. Bounded degree and bounded Mahler measure bound every integer coefficient, so one minimal polynomial would recur infinitely often. Kronecker's theorem excludes measure one for that polynomial. Thus on the zero-gap branch $`M\log t>\log G_M\to\infty`$. The prime number theorem and the forced lcm give $`\log L\ge(1-o(1))M`$. Consequently, on this branch, for **every** fixed $`A>0`$,

~~~math
             |C(t)|=o\!\left(\exp(-A/\log t)\right)
                        \qquad (t\downarrow1).
~~~

An independent lower bound $`|C(t_j)|\ge\exp(-A/\log t_j)`$ for one fixed $`A`$ along a sequence $`t_j\downarrow1`$ would therefore also prove a positive gap. The original level-31 parity product has a separate fixed modular equation. The inequalities here concern a Petersson integral of a cusp form known to exist on both branches. [Fixed equation for the original product](../2026-12-16/a-symmetric-modular-equation-for-the-first-drop-product-and-its-square-argument.md)

## The original level-31 generating function

The same estimate applies directly to the exponents of the benchmark parity product. Let $`u_m=(G_{64m^6}/1024)\bmod2`$ in $`\{0,1\}`$, so that the original product is $`V(q)=q^{-30}\prod_m(1-q^m)^{24u_m}`$. Without a drop $`u_m=\mathbf{1}_{31\nmid m}`$ and $`V=\Delta(z)/\Delta(31z)`$. After a drop, if $`M_0`$ is the first omitted nonmultiple of 31 and $`b=(17/6)^{1/6}`$, every eligible index below $`M_0`$ survives and every survivor is below $`bM_0`$. Also $`u_1=1`$ and $`u_{2m}\le u_m`$. [Parity theorem and modular unit](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Bound on the transition interval](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md)

Form $`H(z)=\Delta(z)+\sum_m(u_m-u_{2m})\Delta(6mz)`$. The fixed dilation by six ensures that both small primes occur in its least level after even the earliest possible omission. Use the same normalized Fricke correlation, now denoted by $`C_H`$, at the least level $`L_H`$ of $`H`$. It equals one without a drop, since doubling preserves the full selector. After any drop the sum contains at least one dilation, by following the powers of two from $`u_1=1`$. The cusp-zero argument gives $`L_H=6\mathop{\mathrm{lcm}}\{m:u_m>u_{2m}\}`$, and the same triangle bound gives $`|C_H|<1/6`$.

In (1) one can replace $`M,L,C(t)`$ by $`M_0,L_H,C_H`$ and take any $`0<c<1/2-(b-1)/(2e)`$. Indeed every nonmultiple of 31 below $`M_0`$ divides a terminal index by following its doubling chain. The terminal indices are below $`bM_0`$. In the prime count the fixed primes $`2,3,31`$ affect only the small-prime estimate, and the optional interval now has length $`(b-1)M_0`$. The two oldform indices in a pairing are each at most $`6bM_0`$ before applying Fricke, so discarding their prime factors still costs $`O_K(\log M_0)`$. This proves the estimate using the original minimum-score bits.
