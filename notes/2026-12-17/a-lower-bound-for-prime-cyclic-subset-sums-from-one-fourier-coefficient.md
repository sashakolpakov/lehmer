# A lower bound for prime cyclic subset sums from one Fourier coefficient

Let $`p`$ be an odd prime, $`n=\lceil\log_2 p\rceil`$ and $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$, including zero, and put $`g=\ln Y_n(x)/n`$. The following bound uses a single odd Fourier index $`N`$ and applies simultaneously to all eligible prime multipliers in the specified width range.

For the minimal polynomials $`P`$ of nontorsion algebraic units let $`H_P=\ln M(P)`$ and $`B_D=\min_{\deg P\le D} H_P`$ for integer $`D\ge2`$. Let $`P^{[m]}`$ be the monic polynomial of the powered conjugates with multiplicity, and put $`g_m=\min_P\ln(2^{\deg P}\|P^{[m]}\|_1)`$. Normalize the odd coefficients of the doubling difference of the log-score series by

~~~math
 K_N=\frac{1}{\tau(N)\ln2}\sum_{m\mid N}(2g_m-g_{2m}),\qquad N\ {\rm odd}.
~~~

Here $`\tau(N)`$ counts divisors. This is the Fourier coefficient of $`(I-U_2)\sum_m g_m q^m/(1+q^m)`$ divided by $`\tau(N)\ln2`$. The formula uses the actual minima at finite widths, independently of $`p,x`$. [Level-two coefficient identity](testing-the-first-drop-against-one-level-two-eisenstein-series.md#positivity-and-the-exact-limiting-measure)

## Transfer at a single coefficient

There are absolute constants $`C,c>0`$ such that for sufficiently small $`g`$ and sufficiently large eligible primes the following holds. Write $`v=\ln(1/g)`$, $`V=v-2\ln v-C>0`$, and $`T=2n\ln2/V`$. At any odd index $`N`$ put $`a_N(T)=\#\{m\mid N:m\ge T\}/\tau(N)`$. Whenever $`a_N(T)>0`$,

~~~math
 B_{\left\lfloor 2+(K_N-2)/a_N(T)\right\rfloor}
       \le g+C e^{-c v^2}.                                                \tag{1}
~~~

In particular, for every odd $`N\ge T^2`$ one can use $`D=\lfloor2K_N-2\rfloor`$ in (1). This includes every odd $`N\ge n^2`$ once $`g`$ is small enough. The stronger threshold $`T^2`$ saves a factor of order $`\ln^2(1/g)`$ in the required Fourier index.

Indeed let $`d_m`$ be the least winning degree at width $`m`$. Testing its polynomial at twice that width gives $`2g_m-g_{2m}\ge d_m\ln2`$. Every nontorsion unit has degree at least two, so

~~~math
 K_N\ge 2+a_N(T)\big(\min_{m\mid N,\,m\ge T} d_m-2\big).
~~~

Choose a divisor realizing the minimum on the right. The score at that divisor obeys $`g_m/m\ge B_{d_m}`$, since the coefficient norm is at least the Mahler measure. In the other direction the marked-unit estimate at this prime supplies one unit of degree $`d`$ and log measure $`H`$ with $`H+(d/n)V\le g+Ce^{-cv^2}`$. Its log score at width $`m`$ is at most $`mH+2d\ln2`$. Thus $`g_m/m\le g+Ce^{-cv^2}`$ for every $`m\ge T`$, proving (1). If $`N\ge T^2`$, the involution $`m\mapsto N/m`$ puts at least half the divisors at or above $`T`$. [All-prime marked-unit estimate (2)](how-many-prime-field-digits-one-short-graeffe-score-certifies.md#paying-for-the-degree-at-the-shorter-width)

## Consequences at prime widths

**A finite certificate of exponential growth.** For each fixed $`M\ge2`$ there exist $`c_M>0`$ and $`p_M`$ such that a single odd $`N`$ with $`K_N\le M`$ guarantees $`Y_n(x)\ge e^{c_M n}`$ at every eligible $`p\ge p_M`$ with $`n\le\sqrt N`$. Indeed $`B_{\lfloor2M-2\rfloor}>0`$ by bounded-degree finiteness and Kronecker's theorem. Choose $`c_M`$ small enough that $`T\le n`$ and $`g+Ce^{-cv^2}<B_{\lfloor2M-2\rfloor}`$ for $`0<g<c_M`$. This would contradict (1).

**A growing coefficient still gives a rate.** Along any sequence with $`g\to0`$ and odd $`N\ge T^2`$, one has $`K_N\to\infty`$ and

~~~math
 g\ \ge\ (9/4-o(1))\left(\frac{\ln\ln K_N}{\ln K_N}\right)^3 .
 \tag{2}
~~~

Indeed Louboutin's large-degree lower bound and bounded-degree finiteness give $`B_D\ge(9/4-o(1))(\ln\ln D/\ln D)^3`$. The error in (1) is $`o(g)`$, and multiplication of a growing cutoff by two has no effect on this scale. For example, one coefficient bounded by $`(\ln n)^A`$ at some odd $`N\ge n^2`$, for a fixed $`A>0`$, gives $`g\ge(9/(4A^3)-o(1))(\ln\ln\ln n/\ln\ln n)^3`$ as $`n\to\infty`$. This improves the degree-based bound using $`n`$ whenever such a coefficient estimate is available. [Louboutin's constant, Voutier, p. 2](https://arxiv.org/pdf/1211.3110#page=2)

Equivalently a single sequence of slow prime multipliers forces, uniformly over *all* odd $`N\ge T^2`$,

~~~math
 \ln K_N \ge
 \left(\frac{(9/4)^{1/3}}{3}-o(1)\right)g^{-1/3}\ln(1/g).
~~~

To invert (2), put $`b=\ln K_N`$. First $`b/\ln b\ge((9/4)^{1/3}-o(1))g^{-1/3}`$ implies $`\ln b\ge(1/3-o(1))\ln(1/g)`$, and substitution yields the display. Uniformity follows by applying (1) to any sequence of choices of $`N`$. A bounded coefficient at arbitrarily large odd indices would prove a positive uniform binary exponent. That coefficient bound for the unrestricted scores remains open.

A fitted cusp form can also be allowed in the finite certificate. Fix a trivial-character weight-two cusp space at level $`L`$, and take the odd prime $`\ell`$ and finite $`J`$ from the positive Hecke identity. For odd $`N\ge T^2`$ coprime to $`\ell`$ use the infimum over $`f`$ in that space of the maximum, for $`0\le j\le J`$, of the real coefficient of $`F-f`$ at $`\ell^jN`$ divided by $`\tau(\ell^jN)\ln2`$, where $`F`$ is the doubling difference above. This quantity is at least $`\min_{0\le j\le J}K_{\ell^jN}`$ since the positive identity gives a nonpositive real coefficient of $`f`$ at one of the indices. Each index is at least $`T^2`$. Thus the fitted quantity may replace $`K_N`$ in the median version of (1) and its consequences even when the fitting form changes with $`N`$. [Positive coefficient identity](testing-the-first-drop-against-one-level-two-eisenstein-series.md#a-sparse-coefficient-test)
