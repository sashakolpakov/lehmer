# Whole-circle Eisenstein approximation from three real score values

At integer width $`m`$ let $`g_m=\min_P\ln(2^{\deg P}\|P^{[m]}\|_1)`$, where $`P`$ ranges over minimal polynomials of nontorsion algebraic units, $`P^{[m]}`$ raises the roots to their $`m`$th powers with multiplicity, and the norm sums the absolute coefficients. Write $`H_P=\ln M(P)`$ and $`h=\inf_P H_P`$. For $`|q|<1`$ define

~~~math
 B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m},\qquad
 E_0(q)=\sum_{m\ge1}m\frac{q^m}{1+q^m}.
~~~

Adding $`1/24`$ to $`E_0`$ gives the weight-two Eisenstein series $`(2E_2(2z)-E_2(z))/24`$ on $`\Gamma_0(2)`$, with $`q=e^{2\pi iz}`$. Its Fourier coefficient at $`2^v l`$ for odd $`l`$ is $`\sigma_1(l)`$, independent of $`v`$. [Weight-two Eisenstein series, Stein](https://wstein.org/books/modform/modform/eisenstein.html)

For real $`X\ge2`$ put $`r_X=e^{-1/X}`$. Fix the scalar at each radius by matching the value at the positive real point. Set

~~~math
 A(X)=\frac{B(r_X)}{E_0(r_X)},\qquad
 R(X)=\max_{|q|=r_X}|B(q)-A(X)E_0(q)|,\qquad
 D(X)=2B(r_X^2)-B(r_X)-B(-r_X).
~~~

**Theorem.** At every dyadic $`X\ge2`$, with an absolute constant $`C`$,

~~~math
                     0\le\frac{D(X)}4\le R(X)\le C D(64X).               \tag{1}
~~~

The errors on whole circles satisfy $`\sum_{j\ge1}4^{-j}R(2^j)<\infty`$ unconditionally. A positive log-measure gap $`h>0`$ is equivalent to either of the following conditions.

~~~math
 \sum_{j\ge1}\frac{R(2^j)}{B(r_{2^j})}<\infty,\qquad
 \sum_{j\ge1}\frac{D(2^j)}{B(r_{2^j})}<\infty.                         \tag{2}
~~~

The second test requires three real evaluations per scale. The distinction between the normalizing factors $`X^2`$ and $`B(r_X)`$ matters when $`B(r_X)/X^2`$ tends to zero.

## Controlling every angle

Put $`u_m=2g_m-g_{2m}`$. For any winner $`P`$ at $`m`$, multiplying $`P^{[m]}(T)`$ by $`P^{[m]}(-T)`$ gives $`P^{[2m]}(T^2)`$ up to sign. Submultiplicativity of the coefficient norm gives $`u_m\ge(\deg P)\ln2`$. The positive kernel and the corresponding Eisenstein identity are

~~~math
 D(X)=\sum_{m\ge1}\frac{u_m}{\sinh(2m/X)},\qquad
 2E_0(r_X^2)-E_0(r_X)-E_0(-r_X)=0.
~~~

Indeed for $`b_n=[q^n]B`$ and $`n=2^v l`$ with $`l`$ odd, expansion gives $`b_n-b_{2n}=\sum_{e\mid l}u_{2^v e}`$. Summing $`2(b_n-b_{2n})r_X^{2n}`$ proves the formula. The maximum principle at $`r_X^2`$ gives $`D(X)/4\le\|B-aE_0\|_{r_X}`$ for every complex $`a`$, where the norm is the supremum on the circle. [Fixed-form comparison](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#the-three-values)

Introduce the decreasing envelope $`\rho(t)=\min_P(H_P+(\deg P)\ln2/t)`$. These minima exist by bounded degree and bounded measure after testing a fixed competitor. The coefficient bounds $`M(P)^m\le\|P^{[m]}\|_1\le 2^{\deg P}M(P)^m`$ give $`\rho(m)\le g_m/m\le\rho(m/2)`$. For dyadic $`s\ge1/2`$ set $`\delta_s=\rho(s)-\rho(2s)`$. Every winner at $`4s\le n<8s`$ has height at most $`\rho(2s)`$. Testing that winner at $`s`$ gives $`(\deg P)\ln2\ge s\delta_s`$. Each of these disjoint blocks has $`4s`$ indices, whence

~~~math
          D(64X)\ \ge\sum_{s=1/2,1,2,\ldots}
                         \frac{4s^2\delta_s}{\sinh(s/(4X))}.              \tag{3}
~~~

On the circle, the error with scalar $`\rho(X)`$ is at most $`\sum_m m|g_m/m-\rho(X)|/(e^{m/X}-1)`$. On a dyadic block $`t\le m<2t`$ with $`t\le X/2`$, the absolute difference is at most $`\sum_{t/2\le s\le X/2}\delta_s`$. With $`t\ge X`$ it is at most $`\sum_{X/2\le s\le t}\delta_s`$. In the first range $`m/(e^{m/X}-1)\le X`$, and the block lengths contributing to any $`s`$ sum to at most $`4s`$. In the second range the sum of the weights for $`m\ge\max(X,s)`$ is at most $`C X^2(1+s/X)e^{-s/X}`$ by the geometric series and its derivative. The first bound $`4Xs`$ for $`s\le X/2`$ and the second for $`s\ge X/2`$ are each at most a constant times the kernel in (3). Thus $`\|B-\rho(X)E_0\|_{r_X}\le CD(64X)`$.

Since $`E_0`$ has nonnegative coefficients, $`\|E_0\|_{r_X}=E_0(r_X)`$. Also $`|A(X)-a|E_0(r_X)\le\|B-aE_0\|_{r_X}`$ by evaluating at $`r_X`$. Taking $`a=\rho(X)`$ proves (1). This also shows that fitting at the positive real point is within a factor two of the best complex scalar fit.

## Changing the normalization

The sum $`\sum_m u_m/m^2`$ converges. Indeed $`u_m\le2m(\rho(m/2)-\rho(2m))`$. On $`t\le m<2t`$ for dyadic $`t`$, the sum of $`u_m/m^2`$ is at most $`C(\delta_{t/2}+\delta_t+\delta_{2t})`$, and the $`\delta_s`$ telescope. By Tonelli's theorem and the change of variables $`v=2m/X`$,

~~~math
 \int_0^\infty \frac{D(X)}{X^3}\,dX
   =\frac{\pi^2}{16}\sum_{m\ge1}\frac{u_m}{m^2}.
~~~

Here $`\int_0^\infty v/\sinh v\,dv=\pi^2/4`$ by the positive odd exponential series. Since $`D`$ is increasing, the integral bounds $`\sum_{j\ge1}4^{-j}D(2^j)`$ up to an absolute factor. Equation (1) proves the unconditional summability for $`R`$.

Uniformly for $`X\ge2`$ we have $`B(r_X)\asymp X^2\rho(X)`$. For the lower bound retain the terms $`X/2\le m\le X`$. For the upper bound, $`t\rho(t)`$ is increasing, so $`g_m\le2X\rho(X)`$ for $`m\le2X`$. For $`m>2X`$ use $`g_m\le m\rho(X)`$ and sum the exponential tail. In particular $`B(r_{64X})/B(r_X)`$ is bounded absolutely, and (1) gives the equivalence of the two convergence conditions in (2).

The fixed-polynomial bounds give $`g_m/m\to h`$. The value $`A(X)`$ averages these ratios with positive weights $`m/(e^{m/X}+1)`$ of total size $`\asymp X^2`$, so $`A(X)\to h`$. If $`h>0`$, then $`B(r_X)\asymp_h X^2`$ for large $`X`$, proving (2). Conversely the maximum principle at $`r_X^2=r_{X/2}`$ gives

~~~math
 \left|\frac{A(X/2)}{A(X)}-1\right|
 \le \frac{E_0(r_X)}{E_0(r_{X/2})}\frac{R(X)}{B(r_X)}
 \le C\frac{R(X)}{B(r_X)} .
~~~

Summability makes the logarithms of the successive positive ratios absolutely summable on the tail. Their product then has a finite positive limit. Hence $`h>0`$.

## The size of a sufficient improvement

Write $`W(X)=(\ln\ln X)^3/(\ln X)^4`$ and $`L(X)=(\ln\ln X/\ln X)^3`$ for large $`X`$. If $`h=0`$, then

~~~math
       \limsup_{X\to\infty}\frac{D(X)}{X^2 W(X)}
                     \ \ge\ \frac{27\pi^2\ln2}{32}.                     \tag{4}
~~~

Here the upper limit ranges over all real $`X`$. In particular a bound $`D(X)=o(X^2 W(X))`$ on the dyadic tail would prove a positive gap, since monotonicity extends the little-oh estimate to all real scales.

The arithmetic input at zero gap is $`\liminf_{M\to\infty}L(M)^{-1}\sum_{m\ge M}u_m/m^2\ge(9/2)\ln2`$. This follows from the proved tail formula for the unrestricted scores, including its error for changing minimizers, and Louboutin's degree bound. [Tail formula and lower bound, equations (3) and (4)](the-critical-quadratic-moment-of-the-unrestricted-score-coefficients.md#the-tail-on-each-fixed-progression-of-multiples) · [Louboutin's bound in Smyth’s survey, §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

Integrate $`D(X)/X^3`$ from $`Y`$ to infinity. Retain $`m\ge Y\ln Y`$. The factor multiplying $`u_m/m^2`$ is $`\tfrac14\int_0^{2m/Y}v/\sinh v\,dv=\pi^2/16+o(1)`$ uniformly there, and $`L(Y\ln Y)\sim L(Y)`$. The integral is at least $`(9\pi^2\ln2/32-o(1))L(Y)`$. Since $`\int_Y^\infty W(X)\,dX/X\sim L(Y)/3`$, this proves (4).

The constant in (4) is attained by the abstract integer-score family $`g_m=cmL(m)+O(1)`$ at $`c=9/4`$. This family can preserve any finite prefix of the genuine scores and all integer-power score inequalities. Differentiating $`L`$ in $`\ln m`$ gives $`u_m\sim6c\ln2\,mW(m)`$. Substitution in the positive kernel yields $`D(X)/(X^2W(X))\to(3\pi^2/8)c\ln2`$. For the Riemann sum, $`W(m)/W(X)`$ is bounded for $`\sqrt X\le m\le X^2`$ and tends uniformly to one on compact subintervals of $`0<m/X<\infty`$. Below $`\sqrt X`$ the sum costs $`O(X^{3/2})`$ using $`u_m=O(m)`$. Above $`X^2`$ the kernel is exponentially small. The integral of $`v/\sinh(2v)`$ is $`\pi^2/16`$. This exhibits the additional arithmetic information needed for a strict improvement. [Construction of the abstract family](degree-windows-and-sharpness-of-the-two-radius-eisenstein-criterion.md#sharpness-for-abstract-integer-scores)

For the stronger assertion that the degree-ten benchmark never loses, an existing estimate shows that $`\liminf_{X\to\infty}D(X)/(X\ln X)<28\ln2`$ would exclude a first drop. Both the strict improvement in (4) for the actual polynomials and the benchmark upper estimate remain open. [Proof of the benchmark threshold](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#the-three-values)
