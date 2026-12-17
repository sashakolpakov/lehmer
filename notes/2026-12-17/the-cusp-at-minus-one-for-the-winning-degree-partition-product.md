# The cusp at minus one for the winning-degree partition product

For each degree cutoff $`D\ge10`$, let $`d_{D,n}`$ be the least degree minimizing $`2^{\deg P}\|P^{[n]}\|_1`$ among minimal polynomials of nontorsion algebraic units of degree at most $`D`$. The roots of $`P^{[n]}`$ are the $`n`$th powers of the roots of $`P`$, with multiplicity, and the norm sums the absolute coefficients. Write $`E_D`$ for the least degree attaining the minimum Mahler measure at the same cutoff. Define

~~~math
 \Pi_D(q)=\prod_{n\ge1}(1-q^n)^{-d_{D,n}},\qquad
 C_2(D)=\frac{4}{\zeta(2)}
           \lim_{t\downarrow0}t\log|\Pi_D(-e^{-t})| .
~~~

**Theorem.** Let $`G=\sum_{j\ge0}(-1)^j/(2j+1)^2`$ be Catalan's constant and put $`c=2G/(\pi\ln 2)`$. The limit exists for every cutoff, and

~~~math
                       C_2(D)\ge E_D-c(E_D-2).
~~~

If the degree-ten benchmark persists, $`C_2(D)=10`$ at every cutoff. A first drop forces $`C_2(D)>28`$ at every sufficiently large cutoff, by the power-sum estimate below. Thus $`\liminf_{D\to\infty} C_2(D)\le28`$ would prove benchmark optimality. Even a finite limit inferior would prove that a nontorsion unit attains the global minimum measure, giving a positive gap above one. The independent upper bound for the actual products remains open. These statements take $`t\downarrow0`$ first at fixed $`D`$, then let $`D`$ grow.

The cusp is always $`q=-1`$. The earlier single-cusp formula selects a denominator depending on $`D`$ to avoid the torsion in a group of phases. Here the order-two cusp can interact with that torsion. The angular mean of the coefficient norm controls its contribution. [Cutoff-dependent denominator and formula](a-prescribed-rational-cusp-for-the-winning-degree-partition-product.md) · [Quasimodular approximation at rational cusps](a-power-saving-at-rational-cusps-for-bounded-winning-degrees.md)

## The even and odd contributions

Fix $`D`$ and put $`E=E_D`$. Take a degree-$`E`$ polynomial attaining the minimum measure $`\mu`$ at this cutoff. The score of any polynomial of degree $`d`$ and measure $`M`$ lies between $`2^dM^n`$ and $`4^dM^n`$. Bounds on degree and measure bound the integer coefficients. Consequently all possible winners at the cutoff belong to a finite family, and eventually only polynomials of measure $`\mu`$ can win. In particular every late winning degree is at least $`E`$. The winning degrees have Cesàro means $`A_{\rm even},A_{\rm odd}`$ on the even and odd progressions, with each mean normalized by the size of its own progression. Indeed the event that a given degree wins in the finite family is a Boolean combination of signs of real linear recurrence sequences, also after passing to a progression. Expanding its indicator in products of signs reduces existence of the mean to the positivity-density theorem, since a product of real recurrences is itself a recurrence. [Progression means for the actual minimizers](../2026-12-16/the-partition-product-of-the-least-winning-degrees.md) · [Bell and Gerhold](https://arxiv.org/abs/math/0506398)

Expanding the logarithm into harmonics gives

~~~math
 C_2(D)=2 A_{\rm even}-A_{\rm odd}.
~~~

For a harmonic $`j`$, ordinary Abel summation on each progression gives the limit of $`jt\sum_{n\ge1} d_{D,n}(-1)^{jn}e^{-jnt}`$ as $`(A_{\rm even}+(-1)^jA_{\rm odd})/2`$. Its absolute value before passage to the limit is bounded by $`D`$ since $`u/(e^u-1)\le1`$. Summing with weights $`1/j^2`$ is therefore justified. The identity follows from $`\sum_{j\ge1}(-1)^j/j^2=-\zeta(2)/2`$.

## An upper bound on the odd-progression mean

Fix one degree-$`E`$ attainer $`P`$ and let its conjugate pairs on the unit circle be $`e^{\pm i\theta_i}`$, $`1\le i\le s`$. Each $`\theta_i/(2\pi)`$ is irrational since the irreducible polynomial is nontorsion. Also $`2s\le E-2`$. Indeed a nontorsion unit has a conjugate outside the circle by Kronecker's theorem and one inside by its absolute norm one.

For a unit-circle pair the powered quadratic factor has coefficient norm $`2+2|\cos(n\theta_i)|`$. For the roots off the circle the product of the linear-factor norms is $`\mu^n(1+o_P(1))`$. Apply submultiplicativity of the coefficient norm and compare the resulting score with the lower bound $`2^{d_{D,n}}\mu^n`$ for the winner. This gives

~~~math
 d_{D,n}\le E+
 \sum_{i=1}^s \log_2(2+2|\cos(n\theta_i)|)+o_P(1).
~~~

Odd multiples of each fixed angle equidistribute separately around the circle. No simultaneous independence of the angles is needed. For one pair, the average in natural logarithms is

~~~math
 \ln4+\frac{8}{\pi}\int_0^{\pi/4}\ln(\cos u)\,du
       =\frac{4G}{\pi}.
~~~

For the integral, expand $`\log(1+\rho e^{2iu})`$ for $`0<\rho<1`$, take real parts and integrate on $`[0,\pi/4]`$. As $`\rho\uparrow1`$ the integrand converges uniformly to $`\ln(2\cos u)`$. The integrated series converges absolutely, and its value at $`\rho=1`$ is $`\sum_{j\ge0}(-1)^j/[2(2j+1)^2]=G/2`$. Thus

~~~math
 A_{\rm odd}\le E+c(E-2),\qquad
 A_{\rm even}\ge E .
~~~

These bounds prove the theorem's inequality. For a rational check of the separation, the alternating series gives $`G\le1-1/9+1/25-1/49+1/81<921/1000`$. The bounds $`\pi>3.14`$ and $`\ln2>0.692`$ imply $`c<17/20`$. The latter logarithm bound follows already from the first three positive terms of $`2\mathop{\mathrm{arctanh}}(1/3)`$. Hence $`56-54c>101/10`$.

## The cutoff limit

Write $`\tau`$ for the measure of $`T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$. A first loss on the dyadic grid beginning at 64 occurs exactly when a nontorsion unit has measure below $`\tau`$. Under persistence, the ordinary-width comparison gives winning degree ten for all sufficiently large widths at every cutoff $`D\ge10`$. Therefore both progression means equal ten. After a drop, all sufficiently large cutoffs have a minimum measure below $`\tau`$, forcing $`E_D\ge56`$ by the low-degree theorem. Since $`c<1`$, the lower bound at degree 56 applies to every such cutoff. [First-drop equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Ordinary-width comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves) · [Mossinghoff, Rhin and Wu, Theorem 1](https://doi.org/10.1080/10586458.2008.10128872)

If $`C_2(D)`$ stays bounded on an unbounded subsequence, so does $`E_D`$ there. The corresponding attaining polynomials have bounded degree and measure. One recurs along an unbounded subsequence and hence attains the global infimum. Its measure exceeds one by Kronecker's theorem.

The angular estimate supplies essential information about the actual exponents. For example, fix any even $`E\ge56`$ and take $`a_n=E`$ for even $`n`$ and $`a_n=2E-10`$ for odd $`n`$. These periodic integer exponents lie in $`[E,2E-2]`$. Their partition product has normalized cusp value $`2E-(2E-10)=10`$, just as for ten colors at every part size. Indeed its product is $`U(q)^{2E-10}/U(q^2)^{E-10}`$ for $`U(q)=\prod_{n\ge1}(1-q^n)^{-1}`$, an eta quotient up to a monomial. The degree interval alone therefore permits complete cancellation at this cusp. The bound on $`A_{\rm odd}`$ excludes these examples for the winning degrees. [Euler product and eta function](https://dlmf.nist.gov/27.14.iv)

## The size of the error at every rational cusp

Let $`s`$ now denote the **number of individual unit-circle roots** of a least-degree attainer $`P`$, so $`s\le E-2`$. For any primitive $`b`$th root of unity $`\xi`$, put

~~~math
 H_D(\xi)=\frac1{\zeta(2)}\lim_{t\downarrow0}t\log|\Pi_D(\xi e^{-t})|.
~~~

The partition product with exactly $`E`$ colors at every width is $`q^{E/24}\eta(z)^{-E}`$, for $`q=e^{2\pi i z}`$. Its value of $`H_D(\xi)`$ would be $`E/b^2`$. The actual minimization satisfies the following estimate with an absolute implied constant, simultaneously for all denominators after the radial limits,

~~~math
 \left|H_D(\xi)-\frac{E}{b^2}\right|
        \ll \sqrt{E}\ln(2E).
~~~

In particular the relative error tends to zero uniformly for $`b=o(E^{1/4}/\sqrt{\ln(2E)})`$ as $`E`$ grows. At the order-two cusp the explicit bound is much stronger than the single-pair estimate. A first drop implies, at every sufficiently large cutoff,

~~~math
 C_2(D)\ \ge\ 56-
 \frac{\tfrac12\ln55+54\ln(8/7)+\sqrt{54}\ln4}{\ln2}
 \ >\ 28 .
~~~

To prove this, first observe that no quotient of distinct roots of $`P`$ has finite multiplicative order. Otherwise, for a root $`\alpha`$ and some $`k\ge1`$, the field $`F=\mathbb Q(\alpha^k)`$ would be a proper subfield of $`K=\mathbb Q(\alpha)`$. The unit $`\beta=N_{K/F}(\alpha)`$ has smaller degree and is nontorsion because $`\beta^k=(\alpha^k)^{[K:F]}`$. In the height comparison
$`M(\beta)^{[F:\mathbb Q(\beta)]}\le M(\alpha)`$, group the conjugates over each embedding of $`F`$ and use $`\max(1,|\prod z_j|)\le\prod\max(1,|z_j|)`$. This contradicts the minimal choice of $`E`$ among the attainers at cutoff $`D`$. [Relative-norm argument](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

Write the neutral roots as $`\beta_1,\ldots,\beta_s`$ and $`p_j(n)=\sum_{\ell=1}^s\beta_\ell^{jn}`$. On each fixed arithmetic progression the mean of $`|p_j(n)|^2`$ is exactly $`s`$ for every $`j\ge1`$. Every off-diagonal term is a geometric progression with ratio different from one. Thus the upper mean of $`|p_j(n)|`$ is at most $`\sqrt{s}`$ by Cauchy–Schwarz. This is the step that controls cancellation among different neutral pairs.

Let $`Q_n(T)=\prod_{\ell=1}^s(1-\beta_\ell^n T)`$. Its coefficient norm is at most $`\sqrt{s+1}`$ times its supremum on the unit circle by Parseval. For $`0<\rho<1`$ use $`|1-z|\le 2|1-\rho z|/(1+\rho)`$ for $`|z|=1`$, then expand the smoothed logarithms into absolutely convergent Fourier series. Bounding every Fourier term uniformly in $`T`$ gives

~~~math
 \ln\|Q_n\|_1\le\tfrac12\ln(s+1)+s\ln\frac2{1+\rho}
                  +\sum_{j\ge1}\frac{\rho^j}{j}|p_j(n)|.
~~~

For fixed $`D`$ the summable majorant $`s\rho^j/j`$ permits taking progression averages in this inequality. The off-circle factors again cost $`\mu^n(1+o_P(1))`$. Consequently the mean $`A_r`$ of the actual winning degree on **every** progression $`n\equiv r\bmod b`$ satisfies

~~~math
 E\le A_r\le E+B_\rho(s),\qquad
 B_\rho(s)=\frac{\tfrac12\ln(s+1)+s\ln(2/(1+\rho))
                          +\sqrt{s}\ln(1/(1-\rho))}{\ln2}.
~~~

Set $`B_\rho(0)=0`$. For $`s\ge2`$, choosing $`\rho=1-1/\sqrt{s}`$ gives $`B_\rho(s)\ll\sqrt{s}\ln(2s)`$, with constants independent of the progression and cutoff. In the harmonic expansion of $`H_D(\xi)`$ the coefficient of $`A_r`$ is $`(b\zeta(2))^{-1}\sum_{j\ge1}\Re(\xi^{rj})/j^2`$. These $`b`$ coefficients have sum $`1/b^2`$ and sum of absolute values at most one. Substitution proves the all-cusp estimate. The error concerns the limits themselves. A rate of radial convergence uniform in $`D`$ or $`b`$ is not needed.

For the explicit bound at $`-1`$ take $`\rho=3/4`$ and use $`C_2(D)=2A_{\rm even}-A_{\rm odd}\ge E-B_{3/4}(s)`$. The function $`B_{3/4}(s)`$ increases, and $`B_{3/4}(s)/s`$ decreases for $`s>0`$. Also $`B_{3/4}(54)<28`$. For an exact check, $`\sqrt{54}<147/20`$ and $`55^5\,2^{1487}<7^{540}`$ give $`\sqrt{55}(8/7)^{54}4^{\sqrt{54}}<2^{28}`$ after taking tenth roots. It follows that $`E-B_{3/4}(E-2)\ge56-B_{3/4}(54)`$ for $`E\ge56`$.

If the global minimum is attained in degree $`e`$, the cutoff and unrestricted products coincide for all $`D\ge2e`$, since testing that attainer bounds every winning degree by $`2e`$. If the infimum is unattained then $`E_D\to\infty`$ by bounded-degree finiteness, and $`C_2(D)=E_D+O(\sqrt{E_D}\ln(2E_D))`$ tends to infinity. In this case the proof uses successive limits and makes no interchange with the unrestricted product. An independent upper bound of $`28`$ for $`C_2(D)`$ along any unbounded sequence of cutoffs would settle the benchmark.
