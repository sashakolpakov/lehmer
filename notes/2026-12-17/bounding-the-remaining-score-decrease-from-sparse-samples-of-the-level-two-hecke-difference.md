# Bounding the remaining score decrease from sparse samples of the level-two Hecke difference

The minimum scores admit a level-two Eisenstein comparison. Its Hecke relation gives a positive error for the actual scores. Two neighboring radii isolate a scale, and estimates at a sparse sequence of such scales bound the entire remaining decrease in the normalized scores. In particular, a square-root estimate with a logarithmic saving at the doubly exponential scales $`X_j=2^{2^j}`$ would prove a positive uniform gap. The required estimate at those scales remains open.

## The generating function and its modular comparison

For the minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[m]}`$ raise every root to its $`m`$th power with multiplicity. Write $`d_P=\deg P`$, $`H_P=\ln M(P)`$, and let $`\|\cdot\|_1`$ sum the absolute coefficients. Define

~~~math
g_m=\ln\min_P 2^{d_P}\|P^{[m]}\|_1,\qquad b_m=g_m/m,\qquad
h=\inf_P H_P,\qquad B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m}.
~~~

The log score of each candidate lies between $`mH_P+d_P\ln2`$ and $`mH_P+2d_P\ln2`$. These bounds give $`b_m\to h`$ by testing any one polynomial and then taking the infimum. With $`q=e^{2\pi iz}`$, replacing $`g_m`$ by $`m`$ gives the nonconstant part of the weight-two modular form $`(2E_2(2z)-E_2(z))/24`$ on $`\Gamma_0(2)`$. This follows by expanding the divisor sum for $`E_2`$. [Weight-two Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html)

For $`X>0`$ and $`r=e^{-1/X}`$ set

~~~math
 D(X)=2B(r^2)-B(r)-B(-r),\qquad
 A(X)=\frac{D(2X)-2D(X)}{X\ln2},\qquad u_m=2g_m-g_{2m}.
~~~

The level-two Eisenstein series has $`D(X)=0`$ identically. For the scores, expansion in odd multiples gives $`D(X)=\sum_m u_m/\sinh(2m/X)`$. For any winner of degree $`d_m`$ at $`m`$, root squaring gives $`u_m\ge d_m\ln2`$, by the coefficient-norm inequality for the product of $`P^{[m]}(T)`$ and $`P^{[m]}(-T)`$. Consequently

~~~math
 A(X)=\frac1{X\ln2}\sum_{m\ge1}u_m K(m/X),\qquad
 K(t)=\frac1{\sinh t}-\frac2{\sinh(2t)}
     =\tanh(t/2)\,\mathrm{sech}(t)>0.
~~~

The kernel is asymptotic to $`t/2`$ at zero and to $`2e^{-t}`$ at infinity. Its integral is $`\ln2`$. More generally its integral from $`v>0`$ to infinity equals $`\ln(1+\mathrm{sech}(v))`$, by integrating the two hyperbolic cosecants. In particular, for positive integers $`X`$ the tail weight

~~~math
 w_X=\frac{1}{X\ln2}\sum_{m\ge2X}K(m/X)
 \longrightarrow w=\frac{\ln(1+\mathrm{sech}(2))}{\ln2}>0
~~~

by Riemann summation. The earlier cusp integral uses the same kernel integrated over a continuum of heights. [Three-value Hecke identity](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#the-three-values) · [Positive cusp integral](a-positive-cusp-integral-for-the-remaining-decrease-of-the-minimum-score.md#the-integral-at-one-width)

## A bound from arbitrarily spaced samples

**Theorem.** For any strictly increasing sequence of positive integers $`X_j`$ tending to infinity and any $`J`$,

~~~math
 h\ \ge\ b_{X_J}-2\sum_{k\ge J}\frac{A(X_{k+1})}{X_k w_{X_{k+1}}}.
 \tag{1}
~~~

Whenever twice the tail sum is strictly less than $`b_{X_J}`$, the difference gives an explicit positive lower bound for $`h`$. Every term in the tail is nonnegative.

To prove (1), fix integers $`Y\le X`$. Let $`Q`$ win at $`X`$. At every width $`m\ge2X`$, the score bounds give

~~~math
 b_m\le H_Q+2d_Q\ln2/m\le H_Q+d_Q\ln2/X\le b_X.
~~~

If $`P`$ wins at $`m`$, then $`H_P\le b_m`$. Testing $`P`$ at width $`Y`$ gives $`b_Y-b_X\le 2d_P\ln2/Y\le 2u_m/Y`$. Multiply by the positive kernel weights for $`m\ge2X`$ and sum. This proves $`b_Y-b_X\le 2A(X)/(Yw_X)`$. Sum it over consecutive sample pairs and pass to the limit using $`b_{X_j}\to h`$. This argument permits arbitrary ties between winners.

**Two sufficient estimates.** Either of the following independent hypotheses on the actual scores implies $`h>0`$.

1. At $`X_j=2^{2^j}`$, suppose $`A(X_j)=O(\sqrt{X_j}/(\ln X_j)^3)`$. Since $`X_{j+1}=X_j^2`$, the tail in (1) is $`O((\ln X_J)^{-3})`$ by a geometric sum.
2. Write $`R_k=X_{k+1}/X_k\ge2`$. Suppose $`A(X_k)=O(X_k/(\ln X_k)^4)`$ and $`R_k/\ln R_k=o((\ln\ln X_k)^3)`$. This permits the successive ratios themselves to grow, for example $`X_{k+1}=\lceil X_k(\ln\ln X_k)^3\rceil`$ starting at large $`X_1`$.

For both deductions, the unconditional finite-width bound is

~~~math
 b_X\ge\left(\tfrac14-o(1)\right)
             \left(\frac{\ln\ln X}{\ln X}\right)^3.
 \tag{2}
~~~

Indeed a fixed candidate bounds every winning degree by $`O(X)`$ and every winning measure by an absolute constant. At bounded degree this leaves only finitely many unit polynomials, each of positive log measure. At growing degrees use Voutier's bound and eventual monotonicity of $`\ln\ln d/\ln d`$. Estimate (2) strictly exceeds the tail in the first deduction for all sufficiently large $`J`$. [Voutier's effective height bound](https://arxiv.org/abs/1211.3110)

For the second deduction write $`t_k=\ln X_k`$. Up to a fixed factor the $`k`$th summand in (1) is bounded by

~~~math
 \frac{R_k}{t_{k+1}^4}=
 \frac{R_k}{\ln R_k}\frac{t_{k+1}-t_k}{t_{k+1}^4}.
~~~

By the spacing hypothesis, the sum from $`J`$ onward is $`o(\int_{t_J}^\infty (\ln t)^3t^{-4}\,dt)=o((\ln t_J)^3/t_J^3)`$. Indeed on each interval one may lower-bound the numerator of the integrand by $`(\ln t_k)^3`$ and upper-bound its denominator by $`t_{k+1}^4`$. Apply (2) in (1) to conclude. Unconditional summability of $`u_m/m^2`$ gives $`\sum_{j\ge0}A(2^j)/2^j<\infty`$: after interchanging the positive sums, $`\sum_j(m/2^j)^2K(m/2^j)`$ is uniformly bounded by the two endpoint estimates on $`K`$. This supplies no fourth-logarithm rate or spacing of the required good samples. [Critical summability of the Hecke errors](upper-and-lower-estimates-for-the-real-hecke-cusp-from-individual-winning-units.md#the-critical-dirichlet-sum-and-a-bound-along-one-sequence-of-cusp-tails)

## What a first drop would do to the same test

A first drop is a strict loss of the degree-ten benchmark at a dyadic width at least 64. If the benchmark persists, $`A(X)`$ has a limit in $`[11\ln2,16\ln2)`$. If a smaller-measure unit exists, $`\liminf_{X\to\infty} A(X)\ge56\ln2`$. If the infimum is unattained, $`A(X)\to\infty`$.

For the first assertion, the benchmark defects $`u_m`$ are bounded and have Cesàro mean in the stated interval. Indeed for the bounded score excess $`a_m=g_m-mh`$ the mean of $`2a_m-a_{2m}`$ equals the odd-index mean of $`a_m`$, evaluated by the benchmark torus integral. Finitely many initial widths do not affect the mean. A bounded sequence with Cesàro mean $`U`$ has $`A(X)\to U`$ by Riemann summation against $`K/\ln2`$, first on compact subintervals and then using the endpoint bounds. After a strict drop, all sufficiently late winners have degree at least 56 by the low-degree comparison. Positivity of $`K`$ and its unit normalized mass give the lower limit. With an unattained infimum, $`d_m\to\infty`$, since a bounded-degree subsequence would contain a recurring polynomial attaining the limiting score slope. This gives divergence by the same positivity argument. [Benchmark mean and degree bound](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#applying-the-estimate-to-the-minima)

Thus a lower limit strictly below $`56\ln2`$ rules out a first drop. A finite lower limit implies attainment and a positive gap. The weaker, unbounded estimates in (1) can certify a positive gap without assuming attainment. An arithmetic upper estimate giving any of these conclusions for the unrestricted scores is still missing.
