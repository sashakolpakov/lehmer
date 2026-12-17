# A real cusp value separates the two first-drop outcomes

Use the minimum $`G_m=\min_P2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units, where roots are raised to their $`m`$th powers with multiplicity. Put $`g_m=\log G_m`$ and $`h=\inf_P\log M(P)`$. On the unrestricted Lambert series $`L(q)=\sum_{m\ge1}g_m q^m/(1-q^m)`$ apply the weight-two Hecke operator $`T_2`$, whose coefficient at $`n`$ is $`b_{2n}+2b_{n/2}`$ with a zero second term for odd $`n`$. At real $`t>0`$ define

~~~math
 Z(t)=\sum_{k\ge1,\ k\ {\rm odd}}\sum_{m\ge1}e^{-kmt},\qquad
 R(t)=\frac{((3I-T_2)L)(e^{-t})}{Z(t)}.
~~~

The same limiting constant and benchmark interval were established earlier by averaging $`2g_m-g_{2m}`$ directly. The Hecke identity here reads them from the unrestricted Lambert series with an odd-cofactor weight. [Earlier dyadic-defect cusp limit](../2026-12-15/the-cusp-limit-of-the-dyadic-defect-of-the-score.md)

Both functions in the quotient are specified by the ordinary widths without thresholding or subtracting an unknown measure. The limit $`R_*=\lim_{t\downarrow0}R(t)`$ exists in the extended reals.

* It is finite exactly when a unit attains the infimum of Mahler measure.
* If the degree-ten benchmark is optimal, then $`11\log2\le R_*<16\log2`$. The exact value is the four-dimensional torus integral (3) below.
* If any unit has smaller measure than the benchmark, then $`R_*\ge56\log2`$.

Thus an independent bound $`\liminf_{t\downarrow0}R(t)<56\log2`$ would exclude a first drop. An unspecified finite upper bound along a sequence would already prove attainment and hence a positive gap. The first-drop alternative uses the established degree census and the ordinary-width benchmark comparison. [Degree-ten benchmark and its ordinary-width score comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves) · [Low-degree census, Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872)

Summing the geometric progression over odd $`k`$ gives a simpler formula for the same number. The proof below also identifies it with an ordinary Cesàro limit, allowing infinity in both limits.

~~~math
 R_*=\lim_{t\downarrow0}
 \frac{\sum_{m\ge1}(2g_m-g_{2m})/\sinh(mt)}
      {\sum_{m\ge1}1/\sinh(mt)}
 =\lim_{M\to\infty}\frac1M\log\prod_{m=1}^{M}\frac{G_m^2}{G_{2m}} .
~~~

Thus it would suffice to prove that the geometric mean of these score ratios stays strictly below $`2^{56}`$ by a fixed margin on an unbounded sequence of cutoffs. On the benchmark branch its limit is smaller than $`2^{16}`$.

## What the cusp averages

The divisor identity for the Hecke operator and the score inequality at twice a width give

~~~math
 ((3I-T_2)L)(e^{-t})=\sum_{k\ge1,\ k\ {\rm odd}}\sum_{m\ge1}u_m e^{-kmt},
 \qquad u_m=2g_m-g_{2m}\ge d_m\log2,                                    \tag{1}
~~~

where $`d_m`$ is the degree of a winning polynomial at width $`m`$. Indeed $`[q^n]L=\sum_{m\mid n}g_m`$. In $`3[q^n]L-[q^{2n}]L-2[q^{n/2}]L`$ only the divisors $`m`$ with $`n/m`$ odd survive, each contributing $`2g_m-g_{2m}`$. The lower bound follows by testing the same winner at $`2m`$ and multiplying its polynomial by the rotation through $`-1`$. [Hecke inequalities for the scores](hecke-averages-of-the-minimum-scores-and-the-radius-of-their-generating-function.md#convergence-to-a-modular-form)

One has $`Z(t)\sim \log(1/t)/(2t)`$. For $`k\le1/t`$ use $`(e^{kt}-1)^{-1}=1/(kt)+O(1)`$, and for larger $`k`$ the sum is $`O(1/t)`$. Any fixed finite set of widths $`m`$ contributes only $`O(1/t)`$ to $`Z(t)`$.

More generally, for a bounded sequence $`u_m`$ with Cesàro mean $`U`$, the quotient of the sum in (1) by $`Z(t)`$ tends to $`U`$. Abel summation gives $`\lambda\sum_m u_m e^{-\lambda m}\to U`$ as $`\lambda\downarrow0`$. Use this estimate uniformly for odd $`k\le\epsilon/t`$ with $`\lambda=kt`$. The contribution from $`k>\epsilon/t`$ is $`O_\epsilon(1/t)`$ in absolute value. Letting $`\epsilon\downarrow0`$ proves the assertion. For $`u_m\to+\infty`$, discarding finitely many widths shows that the quotient tends to infinity.

A degree-$`d`$ competitor of log measure $`H`$ has log score between $`mH+d\log2`$ and $`mH+2d\log2`$. In particular $`g_m/m\to h`$. If $`h`$ is unattained then the winning degrees tend to infinity. Otherwise a subsequence of winners has bounded degree and bounded measure, so the elementary coefficient bounds put them in a finite set. A recurring winner on that subsequence attains $`h`$. This proves divergence in the unattained case by (1). If a unit has measure below the benchmark $`\tau`$, its score is eventually below $`\tau^m`$. Every subsequent winner then has measure below $`\tau`$, and hence degree at least 56. Equation (1) gives the claimed lower bound.

## Why the limit exists at every attained infimum

Suppose a unit of degree $`D`$ attains $`h`$. Then $`mh\le g_m\le mh+2D\log2`$, and every winner has degree at most $`2D`$ and bounded measure. The pool of possible winners is finite. Eventually only those of log measure exactly $`h`$ can win. For each such polynomial $`P`$, write $`Q_{P,m}`$ for the monic product of $`T-\alpha^m`$ over its unit-circle conjugates. There is a constant $`\rho<1`$ on this finite pool such that

~~~math
 g_m-mh=\min_P\bigl(\deg(P)\log2+\log\|Q_{P,m}\|_1\bigr)+O(\rho^m).       \tag{2}
~~~

Indeed each root inside the unit circle gives a factor exponentially close to $`T`$. For each outside root divide its factor by $`|\alpha|^m`$ to get a factor exponentially close to a scalar of modulus one. Multiplication by these limiting monomials preserves the coefficient norm, and the remaining monic factors have norm at least one. This proves the uniform error in (2).

The right side before the error is a continuous function $`f(m\theta)`$ on a finite-dimensional torus, where $`\theta`$ lists all unit-root arguments divided by $`2\pi`$. Let $`A`$ be the closure of the cyclic group generated by $`\theta`$ and $`2A`$ its image under doubling. Both sequences $`m\theta`$ and $`2m\theta`$ are equidistributed on their respective closed groups in normalized Haar measure. Indeed the average of each character is given by a geometric progression and equals its Haar integral in the limit. Substituting (2) into (1) shows that $`u_m`$ has Cesàro mean $`2\int_A f-\int_{2A}f`$. This proves existence and finiteness of $`R_*`$.

## The degree-ten value

If the benchmark is optimal, the ordinary-width comparison gives $`G_m=2^{10}\|P_0^{[m]}\|_1`$ for every $`m\ge4096`$. Degrees at least 20 have scores strictly above the benchmark upper bound $`2^{20}\tau^m`$, and the comparison handles degrees below 20. The benchmark polynomial has the reciprocal real roots $`\tau,\tau^{-1}`$ and four conjugate pairs on the circle. Its four arguments generate a dense orbit in the four-torus. In fact, if a product of the four selected unit roots with integer exponents is a root of unity, apply a Galois automorphism taking any one selected root to $`\tau`$. The inverse of that selected root is the unique preimage of $`\tau^{-1}`$ and is absent from the four. The absolute value after conjugation is $`\tau`$ to the selected exponent, so that exponent must vanish. This holds in each coordinate.

The closed group and its double are therefore both the entire torus. With normalized Lebesgue measure, the cusp value is exactly

~~~math
 R_*=10\log2+
 \int_{[0,1]^4}
  \log\left\|\prod_{i=1}^4(T^2-2\cos(2\pi x_i)T+1)\right\|_1\,dx.        \tag{3}
~~~

The constant and leading coefficients give the lower bound $`\log2`$ for the integral. Write $`Q`$ for this random degree-eight product with independent uniform arguments. By Parseval and independence,

~~~math
 \mathbb E\|Q\|_2^2=\int_0^{2\pi}(4\cos^2 t+2)^4\,\frac{dt}{2\pi}=454 .
~~~

In fact the mean squared modulus of one quadratic at $`e^{it}`$ is $`4\mathbb E(\cos t-\cos(2\pi x))^2=4\cos^2t+2`$. The integral after expansion is $`16+64+144+160+70`$. Since there are nine coefficients, Cauchy–Schwarz and Jensen bound the integral in (3) by $`\tfrac12\log(9\cdot454)<6\log2`$, using $`4086<4096`$. This gives the strict upper bound.

The two ranges at the cusp are disjoint. A proof that the unrestricted scores fall in the smaller range still requires an upper estimate for their positive average in (1).
