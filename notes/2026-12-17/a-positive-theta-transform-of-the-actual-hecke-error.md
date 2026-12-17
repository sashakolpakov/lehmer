# A positive theta transform of the actual Hecke error

For the minimal polynomial $`P`$ of a nontorsion algebraic unit, write $`d=\deg P`$, $`H_P=\ln M(P)`$ and $`P^{[m]}`$ for the polynomial whose roots are the $`m`$th powers of its roots, with multiplicity. Use the sum of absolute coefficients as the norm. Put

~~~math
 g_m=\min_P\big(d\ln2+\ln\|P^{[m]}\|_1\big),\qquad
 h=\inf_P H_P,\qquad B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m}.
~~~

Replacing $`g_m`$ by $`m`$ gives the nonconstant part of the weight-two Eisenstein series $`(2E_2(2z)-E_2(z))/24`$ on $`\Gamma_0(2)`$, with $`q=e^{2\pi iz}`$. The operator $`U_2`$ takes coefficient $`2n`$ to coefficient $`n`$ and fixes that Eisenstein series. Let $`b_n`$ denote the coefficient at $`n`$ of $`(I-U_2)B`$. [Level-two identity](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#the-three-values) · [Stein, Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html)

**Theorem.** Form the following function directly from those Fourier coefficients, for $`t,X>0`$,

~~~math
 V(t)=\frac{2}{\sqrt{\pi t}}\sum_{n\ge1} b_n e^{-n^2/(4t)},
 \qquad A(X)=2X^2 V'(X^2).
~~~

Then $`A(X)`$ is a positive weighted sum of the errors $`2g_m-g_{2m}`$, on widths of order $`X`$. Its kernel has integral one and Gaussian decay both in $`m/X`$ and in $`X/m`$. It gives two tests.

1. Write $`\lambda`$ for the log measure of the degree-ten Lehmer polynomial. If any degree-$`d`$ unit improves on $`\lambda`$ by $`\delta>0`$, put $`T=2d\ln2/\delta`$. At every $`X\ge1`$,

~~~math
 A(X)\ \ge\ 56\ln2\left(\vartheta_4(0,e^{-\pi^2X^2/T^2})-C/X\right)           \tag{1}
~~~

with an absolute constant $`C`$. A single upper bound $`A(X)\le(56-\epsilon)\ln2`$, for $`0<\epsilon<56`$ and sufficiently large $`X`$ depending on $`\epsilon`$, therefore forces $`\delta\le C_\epsilon d/X`$ simultaneously in every degree.

2. The following bound at all sufficiently large powers of two would prove a positive gap,

~~~math
                      A(X)=O\!\left(\frac{X}{(\ln X)^4}\right).            \tag{2}
~~~

The stronger condition $`\liminf_{X\to\infty}A(X)<56\ln2`$ would rule out any improvement on the benchmark. Both upper estimates for the unrestricted coefficients remain open.

## Theta reciprocity and positivity

Write $`u_m=2g_m-g_{2m}`$. Expanding the Lambert kernel gives $`b_n=\sum_{m\mid n,\ n/m\ {\rm odd}}u_m`$. If a degree-$`d_m`$ polynomial wins at $`m`$, testing it at $`2m`$ and multiplying its powered polynomial by its reflection gives $`u_m\ge d_m\ln2`$. Also $`0\le u_m=O(m)`$ by testing one fixed competitor in $`g_m`$.

Set $`F(y)=\vartheta_4(0,e^{-\pi^2 y})`$. Jacobi inversion and the product formula give

~~~math
 F(y)=\frac{2}{\sqrt{\pi y}}\sum_{k\ge1,\ k\ {\rm odd}}e^{-k^2/(4y)},
 \qquad F'(y)>0,\qquad F(0+)=0,\quad F(+\infty)=1 .
~~~

Indeed the factors $`(1-q^{2n})(1-q^{2n-1})^2`$ are positive and increasing as $`y`$ increases, and the first factor already has strictly positive logarithmic derivative. Substituting the divisor expression for $`b_n`$ gives

~~~math
 V(t)=\sum_{m\ge1}\frac{u_m}{m}F(t/m^2),\qquad
 A(X)=\frac1X\sum_{m\ge1}u_m W(m/X),\qquad
 W(z)=-\frac{d}{dz}F(z^{-2})=2z^{-3}F'(z^{-2}).                         \tag{3}
~~~

In particular $`W>0`$ and $`\int_a^\infty W(z)\,dz=F(a^{-2})`$. The defining series of $`F`$ gives $`W(z)\sim4\pi^2 z^{-3}e^{-\pi^2/z^2}`$ at zero. Its transformed series gives $`W(z)\sim z^2e^{-z^2/4}/\sqrt\pi`$ at infinity. Both expansions can be differentiated on their respective tails, so $`W'`$ is integrable. The Gaussian bounds and $`u_m=O(m)`$ justify the differentiations in (3) on compact intervals of positive $`t`$. [Jacobi inversion](https://dlmf.nist.gov/20.7.viii) · [Jacobi product for the fourth theta function](https://dlmf.nist.gov/20.5.E4)

The transform recovers the original Hecke error at every positive radius. Integrate the defining series of $`V`$ against $`s e^{-st}`$ and use $`\int_0^\infty t^{-1/2}e^{-st-n^2/(4t)}dt=\sqrt{\pi/s}\,e^{-n\sqrt{s}}`$. Integration by parts yields

~~~math
 \int_0^\infty e^{-st}V'(t)\,dt
       =2\sqrt{s}\,\big((I-U_2)B\big)(e^{-\sqrt{s}})\qquad(s>0).
~~~

All sums here are nonnegative. The boundary terms vanish by the Gaussian expansion at zero and polynomial growth of $`b_n`$ at infinity.

## What one scale excludes

The elementary bounds for each competitor's log score are $`mH_P+d\ln2`$ and $`mH_P+2d\ln2`$. If $`H_P=\lambda-\delta`$ then at every $`m>T`$ the minimum is strictly below $`m\lambda`$. Each winner there has log measure below $`\lambda`$ and therefore degree at least 56 by the low-degree census and the nonreciprocal bound. Thus $`u_m\ge56\ln2`$ for every $`m>T`$. For every real $`T\ge0`$, integrability of $`W'`$ bounds the mesh error uniformly,

~~~math
 \left|\frac1X\sum_{m>T}W(m/X)-F((X/T)^2)\right|
 \le\frac{\|W'\|_1+\|W\|_\infty}{X},
~~~

using $`F(+\infty)=1`$ at $`T=0`$. Retaining just these widths in (3) proves (1). For the converse finite-scale assertion take $`X`$ large enough that $`C/X\le\epsilon/112`$. Then $`F((X/T)^2)\le1-\epsilon/112`$ and strict monotonicity bounds $`X/T`$ from above. [Census and nonreciprocal comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent) · [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872)

The limit of $`A(X)`$ is the ordinary Cesàro mean of $`u_m`$, allowing $`+\infty`$. At an attained infimum the $`u_m`$ are bounded and their mean exists by the finite-pool torus formula. Summation by parts against $`W`$ on any fixed compact interval in $`m/X`$ gives the mean times the integral there. Boundedness and the two tails then allow passage to $`(0,\infty)`$. If the infimum is unattained, winning degrees tend to infinity by bounded-degree finiteness. Hence $`u_m\to\infty`$ and even a fixed interval of positive kernel mass forces divergence. In particular if the benchmark is optimal the limit is in $`[11\ln2,16\ln2)`$, while any improvement gives a lower limit of at least $`56\ln2`$ by (1). [Cesàro mean, benchmark integral and degree comparison](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md)

## Why the weaker estimate proves a positive gap

Let $`r(Y)=\min_P(H_P+d\ln2/Y)`$. Then $`r(Y)\downarrow h`$ and $`r(m)\le g_m/m\le r(m/2)`$ by the two score bounds. If $`m\ge4X`$, any winner has $`H_P\le r(2X)`$. Testing that winner in $`r(X)`$ gives $`u_m\ge d_m\ln2\ge X(r(X)-r(2X))`$. Equation (3) at scale $`2X`$ therefore gives, with an absolute constant in the error,

~~~math
 A(2X)\ge X\big(r(X)-r(2X)\big)\big(F(1/4)-O(1/X)\big).                 \tag{4}
~~~

Here $`F(1/4)>0`$ is fixed. Under (2), summing (4) from $`X=2^j`$ through all later dyadic scales gives $`r(2^j)-h=O(j^{-3})`$. A minimizer for $`r(2^j)`$ has degree $`O(2^j)`$ by testing a fixed unit. Dobrowolski's bound and bounded-degree finiteness then give $`r(2^j)\gg(\ln j/j)^3`$. The two inequalities force $`h>0`$. More generally the same proof works under $`A(2^j)=o(2^j(\ln j)^3/j^4)`$, since $`\sum_{k\ge j}(\ln k)^3/k^4\sim(\ln j)^3/(3j^3)`$. [Degree lower bound, Smyth, §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

There is also an unconditional two-sided bound with absolute constants. At every sufficiently large dyadic $`X`$,

~~~math
 \sum_{Y=X,2X,4X,\ldots}\frac{A(Y)}{Y}\ \asymp\ r(X)-h.                  \tag{5}
~~~

For the lower bound, divide (4) by $`2X`$ and telescope in $`X`$. For the upper bound write $`R(Y)=r(Y)-h`$. Then $`R`$ decreases, $`YR(Y)`$ increases, and
$`u_m\le2m(R(m/2)-R(2m))`$ by the two score bounds. For $`m<X`$ we have $`u_m\le4XR(X)`$. Since $`W`$ is bounded, these terms contribute $`O((X/Y)^2R(X))`$ at scale $`Y\ge X`$ to the left side of (5). For $`m\ge X`$, the two kernel tails give a uniform bound on $`\sum_{Y=X,2X,\ldots}(m/Y)^2W(m/Y)`$ by splitting at $`Y=m`$. Thus these terms contribute in total at most a constant times

~~~math
 \sum_{m\ge X}\frac{R(m/2)-R(2m)}m
 \ll\sum_{Z=X,2X,\ldots}\big(R(Z/2)-R(4Z)\big)
 \le 3R(X/2)\le6R(X).
~~~

In particular the series in (5) is always summable. A zero gap forces its tail at $`X=2^j`$ to be at least a constant times $`(\ln j/j)^3`$. This separates the unconditional summability from the rate of decay needed for a gap.

## Which oscillations survive the transform

The multiplier on any real logarithmic frequency is nonzero. More precisely, with $`\eta_D(s)=(1-2^{1-s})\zeta(s)`$,

~~~math
 \int_0^\infty W(z)z^s\,dz
      =2\pi^s\Gamma(1-s/2)\eta_D(-s).                                   \tag{6}
~~~

Both tails make the integral entire in $`s`$. To prove (6), substitute $`y=z^{-2}`$ and expand $`F'(y)=2\pi^2\sum_{n\ge1}(-1)^{n+1}n^2e^{-\pi^2n^2y}`$. Absolute termwise integration holds for $`\Re s<-1`$. Analytic continuation gives the identity elsewhere with removable singularities understood. At $`s=i\xi\ne0`$, the zeta functional equation and the classical zero-free line $`\Re s=1`$ give $`\zeta(-i\xi)\ne0`$, while $`|2^{1+i\xi}|=2`$. At $`\xi=0`$ the integral is one. In particular the average of input $`m^{i\xi}`$ at scale $`X`$ is $`X^{i\xi}`$ times the nonzero factor in (6), up to $`o(1)`$ by Riemann summation. This identifies the exact effect of smoothing at each fixed frequency. [Zeta reflection](https://dlmf.nist.gov/25.4) · [Zero-free line](https://dlmf.nist.gov/25.10.i)
