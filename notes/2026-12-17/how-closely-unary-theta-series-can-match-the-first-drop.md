# How closely unary theta series can match the first drop

For a monic minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[m]}`$ have the $`m`$th powers of its roots, with multiplicity. Write $`d=\deg P`$, let $`M(P)`$ be its Mahler measure, and define

~~~math
 G_m=\min_P 2^d\|P^{[m]}\|_1,\qquad h=\inf_P\ln M(P).
~~~

Here the norm is the sum of the absolute values of the coefficients. A first drop means that some unit has smaller measure than the degree-ten benchmark. The ordinary series with coefficients $`G_m`$ has no meromorphic modular model of integral weight and finite-order character on any finite-index subgroup of the modular group. There are nevertheless exact Jacobi identities for the individual scores, and a coefficient transform of the unrestricted minimum admits a sharp modular approximation theorem. [Ordinary score obstruction](../2026-12-16/why-the-integer-score-series-has-no-meromorphic-modular-model.md)

## Jacobi inversion before taking the minimum

Write $`q=e^{2\pi i\tau}`$ and $`\vartheta(\tau,z)=\sum_{v\in\mathbb Z}q^{v^2}e^{2\pi i v z}`$. For each subset $`I`$ of the labeled roots of $`P`$, choose $`z_I`$ with $`e^{2\pi i z_I}=\prod_{i\in I}\alpha_i`$. Put $`T_j(\tau,z)=\sum_{|I|=j}\vartheta(\tau,z+z_I)`$. At every $`m\ge1`$, the elementary symmetric coefficient of the powered roots is exactly

~~~math
 e_j(\alpha_1^m,\ldots,\alpha_d^m)
 =\frac12[q^{m^2}]
    \left(T_j(\tau,0)+\frac{\partial_z T_j(\tau,0)}{2\pi i m}\right).
~~~

Indeed the two terms at frequency $`m^2`$ come from $`v=m`$ and $`v=-m`$. Differentiation multiplies them by opposite signs after normalization, leaving exactly the positive power. For a reciprocal polynomial, inversion permutes the roots, the derivative term vanishes, and its score becomes $`2^{d-1}\sum_{j=0}^d|[q^{m^2}]T_j(\tau,0)|`$. Root squaring appears directly as the coefficient operator $`U_4(\sum a_nq^n)=\sum a_{4n}q^n`$, since $`U_4\vartheta(\tau,z)=\vartheta(\tau,2z)`$.

The underlying theta function obeys Jacobi inversion,
$`\vartheta(-1/(4\tau),z/(2\tau))=(-2i\tau)^{1/2}e^{\pi i z^2/(2\tau)}\vartheta(\tau,z)`$.
Inversion moves the elliptic arguments. The fixed arguments, the coefficientwise absolute values, and the minimum over polynomials must all be accounted for to deduce a transformation law for the scores. [Jacobi inversion for theta functions](https://dlmf.nist.gov/20.7.E32)

## A sharp coefficient threshold for the unrestricted minimum

For odd $`m`$ let $`c_m=(G_{64m^6}/1024)\bmod 2`$, lifted to zero or one. For odd $`n`$ set $`f_n=(\sum_{m\mid n}c_m)\bmod 2`$, again lifted to zero or one. Set $`f_n=0`$ on even integers. The established score dichotomy gives $`c_m=\mathbf1_{31\nmid m}`$ on persistence. After a drop the set of odd indices with $`c_m=1`$ is finite and contains one. [Seeded parities of the actual scores](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization) · [Fixed-candidate modularity and the divisor transform](../2026-12-15/weight-one-half-theta-series-from-the-candidate-score-parities.md)

Fix $`0<\theta<1`$. At each $`X`$ allow all holomorphic weight-one-half forms on $`\Gamma_1(N)`$ with the standard theta multiplier, $`4\mid N`$ and $`\ln N\le X^\theta`$. Put $`A(X)=\sum_{n\le X} f_n`$. Define $`C_\theta(X)`$ as the largest fraction of these $`A(X)`$ indices at which an allowed form has Fourier coefficient equal to one. The form and level may vary with $`X`$.

**Theorem.** With $`\rho`$ the Dickman function,

~~~math
 \lim_{X\to\infty} C_\theta(X)=
 \begin{cases}
  1 & \text{if the benchmark persists},
  \\ \rho(1/\theta) & \text{if a first drop occurs}.
 \end{cases}
~~~

Both limits are attainable by forms whose coefficients are zero or one and are zero wherever $`f_n=0`$, even beyond the tested interval. In particular the best number of disagreements at *all* indices through $`X`$, divided by $`A(X)`$, tends respectively to zero and $`1-\rho(1/\theta)`$.

On persistence, dividing odd $`n`$ by its full power of 31 leaves an integer whose divisor count is odd precisely when it is a square. Hence the series is exactly $`B_1+B_{31}`$, of level dividing $`496`$, where

~~~math
 B_a(\tau)=\sum_{v\ge1,\ v\ {\rm odd}}q^{av^2}
          =\tfrac12\big(\vartheta(a\tau,0)-\vartheta(4a\tau,0)\big).
~~~

On failure, let $`L`$ be the least common multiple of the finite set of retained odd indices. On odd integers $`f_n`$ depends only on $`\gcd(n,L)`$. Möbius inversion on the divisors of $`L`$ gives fixed integers $`b_d`$ such that $`f_n=\sum_{d\mid L,\ d\mid n}b_d`$ there. The density $`\delta`$ of $`\{n:f_n=1\}`$ is positive, since every integer coprime to $`2L`$ qualifies.

Let $`P^+(n)`$ denote the greatest prime factor, with $`P^+(1)=1`$. For any $`y=X^{\theta+o(1)}`$, Dickman's theorem gives

~~~math
 \sum_{n\le X,\ P^+(n)\le y} f_n
       =(\delta\rho(1/\theta)+o(1))X.
~~~

Indeed, for each $`d\mid L`$ the number of odd multiples of $`d`$ with all primes at most $`y`$ equals $`\Psi(X/d,y)-\Psi(X/(2d),y)`$ once $`y`$ exceeds all prime factors of $`2L`$. Here $`\Psi`$ counts integers with all prime factors at most $`y`$. Dickman's fixed-ratio asymptotic and continuity, by squeezing between fixed exponents, give the corresponding multiple of $`\rho(1/\theta)`$. Summing gives the formula since $`\delta=\sum_{d\mid L} b_d/(2d)`$. [Dickman's theorem, Hildebrand and Tenenbaum, §1](https://tenenb.perso.math.cnrs.fr/PPP/Survey_friables.pdf#page=4)

By Serre–Stark, the positive-index coefficients of any allowed form are supported on indices $`a v^2`$ with $`4a\mid N`$. Take $`y=X^\theta`$. At an index in this support with a prime factor $`p>y`$, either $`p\mid N`$ or $`p^2\mid n`$. The first case covers at most $`X\ln N/(y\ln y)`$ indices, by counting the primes dividing the level. The second covers at most $`X\sum_{j>y}j^{-2}`$. Both are $`o(X)`$, uniformly in the form. Combining with the smooth count and $`A(X)\sim\delta X`$ proves the upper bound. [Serre–Stark basis theorem, Theorem 7.1](https://math.berkeley.edu/~reb/papers/reflor/reflor.pdf#page=13)

For sharpness put $`y=X^\theta/(\ln X)^2`$ and let $`L_y`$ be the product of odd primes through $`y`$. For sufficiently large $`X`$ use the form

~~~math
 F_y(\tau)=\sum_{d\mid L} b_d\sum_{a\mid L_y} B_{da}(\tau).
~~~

Its level divides $`16LL_y`$ and meets the budget since $`\ln L_y\le y\ln y`$. At odd $`n`$ divisible by $`d`$, the decomposition of $`n/d`$ as a squarefree integer times an odd square is unique. All primes dividing $`d`$ are at most $`y`$. Thus the inner sum contributes one precisely when every prime greater than $`y`$ has even valuation in $`n`$. At even $`n`$ every summand vanishes. It follows at every index that

~~~math
 [q^n]F_y=f_n\,\mathbf1_{\text{every prime }p>y\text{ has even valuation in }n}.
~~~

This matches every smooth index without any false positive. The smooth count attains the upper limit.

## A test that uses only the score coefficients

At $`\theta=1/2`$ the fraction on the drop branch is $`\rho(2)=1-\ln2`$. No form needs to be fitted to test the distinction. Set $`H(X)=\sum_{n\le X,\ P^+(n)>\sqrt X} f_n`$. Then

~~~math
 \frac{H(X)}{A(X)}\ \longrightarrow
 \begin{cases}
  0 & \text{on persistence},
  \\ \ln 2 & \text{after a drop}.
 \end{cases}
~~~

On persistence $`H(X)=0`$ for $`X\ge31^2`$ by the two-square-class formula. After a drop, once $`\sqrt X>\max(2,L)`$, each counted integer has a unique factorization $`n=pk`$ with prime $`p>\sqrt X`$, and $`f_{pk}=f_k`$. Hence $`H(X)=\sum_{\sqrt X<p\le X}A(X/p)`$ exactly. Periodicity gives $`A(u)=\delta u+O_L(1)`$, and partial summation from the prime number theorem shows that the sum of reciprocals of the primes in this range tends to $`\ln2`$, also giving the limit directly. [Prime number theorem](https://dlmf.nist.gov/27.12.E4)

The same theorem tests any specified positive gap. Fix $`0<t\le\ln 2`$ and replace $`c_m`$ at odd $`m`$ by $`\mathbf1_{G_m\ge e^{tm}}`$. If $`h\ge t`$ then every odd index is retained and the divisor-parity series is just $`B_1`$ of level dividing 16, since the number of divisors of an odd integer is odd exactly at squares. For this version the dichotomy follows from the elementary bounds $`M(P)^m\le\|P^{[m]}\|_1\le 2^dM(P)^m`$ alone. The lower bound follows from Jensen's formula and the upper bound by multiplying the norms of the linear factors. If $`h<t`$, testing one unit with $`\ln M(P)<t`$ excludes all sufficiently large indices since $`2^d\|P^{[m]}\|_1\le4^d M(P)^m`$. Index one survives since $`d\ge2`$. The finite-set proof therefore applies unchanged. [Threshold selector and score bounds](the-first-missing-odd-score-from-the-value-at-one-cm-point.md)

For either selector, placing at least one third of the nonzero coefficients on integers with greatest prime factor at most $`\sqrt X`$ along an unbounded sequence would certify persistence of the corresponding bound, since $`1/3>1-\ln2`$. The modular approximation theorem gives the sharp alternative. Establishing that one-third inequality for the unrestricted scores remains open.

To see which information a proof must use, truncate the benchmark pattern to $`c_m=\mathbf1_{31\nmid m}\mathbf1_{m\le K}`$ at any $`K\ge1`$. This preserves $`c_{rm}\le c_m`$ at odd indices and every benchmark coefficient through $`K`$. Its finite retained set nevertheless gives the smaller limit. Thus the initial coefficients and divisibility of the retained indices alone cannot supply the one-third estimate.
