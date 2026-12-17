# A divisor Eisenstein correction on the whole circle for the ordinary scores

Let $`P`$ range over minimal polynomials of nontorsion algebraic units. Form $`P^{[m]}`$ by raising its roots to their $`m`$th powers with multiplicity, and let $`\|\cdot\|_1`$ sum the absolute coefficients. Put $`g_m=\min_P\ln(2^{\deg P}\|P^{[m]}\|_1)`$. Write $`\lambda=\ln M(P_0)`$ for the log Mahler measure of the degree-ten Lehmer polynomial. A first drop means that some unit has measure smaller than this benchmark, equivalently that the benchmark loses at some dyadic width from 64 onward. [Arithmetic equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

Define three series on the open unit disk by

~~~math
 B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m},\qquad
 E_0(q)=\sum_{m\ge1}m\frac{q^m}{1+q^m},\qquad
 J(q)=\sum_{m\ge1}\frac{q^m}{1+q^m}.
~~~

Here $`E_0+1/24`$ is a holomorphic weight-two Eisenstein series on $`\Gamma_0(2)`$. If $`D(q)=\sum_{n\ge1}d(n)q^n`$, where $`d(n)`$ counts divisors, then $`J(q)=D(q)-2D(q^2)`$. The divisor series has a classical Eisenstein period. Bettin and Conrey give the analytic continuation of its inversion difference. Thus the comparison functions are explicit before the minimization. [Stein, Theorem 5.8](https://wstein.org/books/modform/modform/eisenstein.html) · [Bettin and Conrey, Period functions and cotangent sums](https://arxiv.org/abs/1111.0931)

Use $`\|F\|_X=\max_{|q|=\exp(-1/X)}|F(q)|`$ and the fixed benchmark constant

~~~math
 C_0=10\ln2+\int_{[0,1]^4}
 \ln\left\|\prod_{i=1}^4(T^2-2\cos(2\pi t_i)T+1)\right\|_1\,dt ,
 \qquad 11\ln2\le C_0<16\ln2 .
~~~

**Theorem.** The benchmark's own score series differs from $`\lambda E_0+C_0J`$ by $`O(X)`$ in this norm for every $`X\ge2`$. If the benchmark is optimal, the same estimate holds for the actual minimum series $`B`$. If a first drop occurs, then

~~~math
 \liminf_{X\to\infty}
 \ \inf_{\substack{a\in\mathbb C\\0\le c\le16\ln2}}
 \frac{\|B-aE_0-cJ\|_X}{X\ln X}\ \ge\ 5\ln2 .                    \tag{1}
~~~

Both coefficients in (1) may vary with the radius. Consequently an independent bound strictly below $`5\ln2`$ along an unbounded sequence for this normalized error would exclude a first drop. The upper estimate needed for the unrestricted minima remains open. With only the classical holomorphic modular term, even the benchmark has positive error at scale $`X\ln X`$. [Sharp classical comparison](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md) · [Benchmark integral and its bounds](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#the-degree-ten-value)

For the centered benchmark residual, the error also has a lower bound of order $`X`$ at a fixed irrational angle. The corresponding radial limit is nonzero on a dense set of such angles. Thus the whole-circle benchmark estimate has exact order $`X`$. [Fourier formula and nonzero irrational limits](irrational-radial-limits-of-the-centered-benchmark-score-series.md)

## An estimate uniform in the angle

Let $`e_m`$ be bounded, and suppose some $`A\ge0`$, $`0<\eta<1`$ and $`C`$ give

~~~math
 \left|\sum_{\substack{m\le y\\m\equiv j\pmod b}}e_m\right|
 \le C b^A y^{1-\eta}
 \qquad(b\ge1,\ j\in\mathbb Z,\ y\ge1).
~~~

Then $`\|\sum_{m\ge1}e_m q^m/(1+q^m)\|_X\ll X`$. Constants may depend on the sequence bounds. Take $`q=\exp(-1/X+2\pi i\theta)`$. The terms $`m>X`$ cost $`O(X)`$ by geometric decay. Partition the remaining indices into dyadic blocks $`M\le m<2M`$, truncating the last one if needed. Choose $`0<\delta<\min(1/2,\eta/(2A+4))`$. By Dirichlet approximation write $`\theta=a/b+w`$ with $`a,b`$ coprime, $`1\le b\le Q=\lfloor M^{1-\delta}\rfloor`$ and $`|w|\le1/(bQ)`$. The first bounded blocks cost $`O(X)`$.

If $`b>M^\delta`$, divide the block into consecutive runs of length $`b`$. Within each run the phases lie within $`1/Q`$, in turns, of the corresponding points of a translated equally spaced $`b`$-point grid. The same containment holds for an incomplete run. Put $`\rho=\sqrt{M/X}`$. At most $`O(M\rho+M/b)`$ phases are within $`\rho`$ of a half-integer, and the absolute kernel there is $`O(X/M)`$. Off this arc it is $`O(1/\rho)`$ by the elementary bound on $`|1+q^m|`$. The block costs $`O(\sqrt{XM}+XM^{-\delta})`$.

If $`b\le M^\delta`$, fix one residue $`j`$ modulo $`b`$. Along that residue the kernel is the restriction of $`K(t)=z(t)/(1+z(t))`$, where $`z(t)=\exp(-t/X+2\pi i(aj/b+wt))`$. Its supremum plus its total variation for $`M\le t\le2M`$ is $`O((1+M|w|)X/M)`$. Indeed set $`s=M/X`$ and let $`v(t)`$ be the distance of $`aj/b+wt`$ to a half-integer. Then $`|1+z(t)|^2\gg s^2+v(t)^2`$. The radial derivative costs at most $`M/(Xs^2)=1/s`$ in the variation. For the angular derivative, the integral of $`1/(s^2+\mathrm{dist}(u,\tfrac12+\mathbb Z)^2)`$ over one turn is $`O(1/s)`$. The angular interval has length $`M|w|`$. Partial summation on each residue, followed by summing the $`b`$ bounds, costs at most

~~~math
 O\big(XM^{-\eta}b^{A+1}(1+M|w|)\big)=O(XM^{-\eta/2}).
~~~

Summing both kinds of dyadic estimates gives $`O(X)`$ uniformly in $`\theta`$.

## Applying the estimate to the benchmark polynomial

Write $`w_1,\ldots,w_4`$ for one root from each neutral inverse pair of $`P_0`$. They are multiplicatively independent modulo torsion. The benchmark log score at width $`m`$ minus $`m\lambda`$ is $`f(w^m)+O(\kappa^m)`$ for fixed $`0<\kappa<1`$, where $`f`$ is the Lipschitz function in the integral for $`C_0`$, including its constant. These facts follow by factoring off the two real roots and by sending each chosen neutral root in turn to the expanding real root via a Galois automorphism. [Torus formula and independence](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#the-degree-ten-value)

The sequence $`f(w^m)-C_0`$ satisfies the progression bound. Convolve with the product Fejér kernel of truncation $`N`$ in four variables. The uniform error is $`O(\ln(2N)/N)`$, and the resulting polynomial has $`O(N^4)`$ bounded coefficients and the correct constant. For a nonzero character $`k`$ of max norm at most $`N`$ the geometric sum over any class modulo $`b`$ is $`O(1/|1-w^{bk}|)`$. The linear-forms-in-logarithms bound for these fixed algebraic phases gives $`|1-w^{bk}|\gg (2bN)^{-A_0}`$ for a fixed $`A_0>0`$. Thus the centered progression sum is $`O(y\ln(2N)/N+N^4(2bN)^{A_0})`$. Taking $`N`$ a sufficiently small positive power of $`y`$ proves the hypothesis uniformly in $`b,j`$. The exponentially decaying errors have bounded progression sums. This proves the whole-circle estimate for the benchmark. If there is no drop, its scores equal the actual minima at every ordinary width from 4096 onward. A finite change of coefficients costs $`O(X)`$ on the circle. [Linear forms and the torus estimate](the-abscissa-and-hecke-radius-of-the-unrestricted-score-defects.md#what-continuation-would-prove) · [Ordinary-width comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

## Detecting a drop after the correction

Set $`r=e^{-1/X}`$ and $`\mathcal H_X F=2F(r^2)-F(r)-F(-r)`$. Its modulus is at most $`4\|F\|_X`$ by the maximum principle. The level-two identity gives

~~~math
 \mathcal H_X E_0=0,\qquad
 \mathcal H_X(B-cJ)=\sum_{m\ge1}
       \frac{2g_m-g_{2m}-c}{\sinh(2m/X)} .
~~~

After a first drop every sufficiently late winner has degree at least 56 by the degree census and ordinary score comparison. Root squaring gives $`2g_m-g_{2m}\ge d_m\ln2`$ for any winning degree $`d_m`$. Hence uniformly in the displayed range of $`c`$ every sufficiently late numerator is at least $`40\ln2`$. The initial terms cost $`O(X)`$ and the total kernel is $`\tfrac12X\ln X+O(X)`$. Dividing by the norm bound of four gives (1). [Three-value identity and degree test](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#the-three-values)
