# Counting zeros at one Fricke fixed point to test a first drop

Fix a ceiling $`B>0`$ and a threshold $`1<t\le e^B`$. For every minimal polynomial $`P`$ of a nontorsion algebraic unit of degree $`d`$ and log measure $`H=\ln M(P)\le B`$, form the polynomial $`Z_P(Y,z)`$ on $`X_0(2)`$ below. Set $`T=d\ln^2(3d)`$ and $`\eta=1/\lfloor T^{1/4}\rfloor`$. At the same point $`z_*=i/\sqrt2`$ for every input, a proportion $`1-O_B(1/\ln d)`$ of its complex zeros, counted with multiplicity in $`Y`$, satisfy

~~~math
                         |\ln |Y|-H|\le\eta.                            \tag{1}
~~~

The zeros concentrate in a shrinking annulus about the circle of radius $`M(P)`$. The estimate still holds after discarding entire prime powers from the defining resultants. It gives a test at radius $`t/(1+\eta)^2`$. If $`t`$ is a lower bound on all measures, the fraction inside this radius tends uniformly to zero. If one unit has smaller measure, every sufficiently large degree interval $`[D,2D]`$ contains a polynomial for which the fraction tends to one as $`D`$ grows. Both conclusions hold in any fixed angular sector.

The unrestricted minimum gives a separate series. If $`g_m`$ is the minimum log score at width $`m`$, its Lambert series $`B(q)=\sum_m g_m q^m/(1+q^m)`$ has a weight-two Eisenstein leading term. The positive difference $`2B(r^2)-B(r)-B(-r)`$ tests the first drop directly. The construction below takes one polynomial at a time, before minimizing. [Eisenstein approximation and quantitative first-drop criterion](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#the-three-values)

## Specialization at the Fricke fixed point

Take the primes $`q`$ in $`Q=[T,2T]\cap\mathbb P`$ and put $`C_q=|\mathrm{Res}(P,\Phi_q)|`$ with $`\Phi_q`$ the cyclotomic polynomial. For $`\ell\mid C_q`$, $`\ell\ne q`$, set $`L_{q,\ell}=\langle-1,\ell\rangle\subset(\mathbb Z/q\mathbb Z)^\times`$. Use $`k=\lfloor T^{1/3}\rfloor`$ and $`A=\lfloor T^{1/4}\rfloor`$. Retain $`\ell`$ if the subgroup has index greater than $`k`$ and the integers $`1,\ldots,A`$ occupy distinct cosets. Write $`C'_q`$ for the product of the retained prime powers. Define

~~~math
 b_q=\sum_{\ell\ {\rm retained}}\lfloor d\log_2\ell\rfloor v_\ell(C_q),
 \qquad U(z)=\Delta(2z)/\Delta(z),\qquad L_q=6d(q^2-1).
~~~

Use the level-two modular unit $`U`$ in the generating polynomial

~~~math
                 Z_P(Y,z)=\prod_{q\in Q}
                       (1+Y^{L_q}U(z)^{(q+1)b_q}).                      \tag{2}
~~~

The discriminant transformation gives $`U(-1/(2z))=2^{-12}/U(z)`$. At the Fricke fixed point $`z_*`$ the positive real value is therefore exactly $`2^{-6}`$. Each factor of (2) at this point has $`L_q`$ simple zeros, equally spaced in angle at odd multiples of $`\pi/L_q`$. Their common log radius is

~~~math
                         s_q=\frac{(\ln2)b_q}{d(q-1)}.                  \tag{3}
~~~

This is also $`6\ln2`$ times the negative of the Newton slope of the factor at cusp zero. The degree in $`Y`$ was chosen so the ordinary complex radius reads the arithmetic slope with the same normalization. [Discriminant transformation, DLMF](https://dlmf.nist.gov/23.18#E5) · [Fixed-level Newton polygon](the-middle-newton-slope-on-a-fixed-modular-curve-for-binary-collisions.md)

## A uniform annular estimate

The prime number theorem gives $`|Q|\asymp d\ln d`$. There are at most $`d/2+2`$ marked orders such that every subset $`S\subset Q`$ avoiding them, with $`N=\sum_{q\in S}(q-1)`$, satisfies

~~~math
         \left|\sum_{q\in S}(\ln C_q-(q-1)H)\right|
                       \ll_B \sqrt{dN}\ln(3d).
~~~

The totient cutoff is $`2T`$, so the logarithm of the cutoff times the degree is $`O(\ln(3d))`$. Apply the inequality separately to the two signs of deviations exceeding $`\eta(q-1)/4`$. Each resulting set has $`N\ll_B d\ln^2(3d)/\eta^2`$, so the number of additional exceptions is $`O_B(d\ln^2(3d)/(T\eta^2))=o_B(d)`$. [Uniform subset discrepancy, equation (4)](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-bound-uniform-over-subsets-of-orders)

For the unramified factors removed by the coset conditions, the finite paired-resultant inequality applies to any set of prime orders greater than $`\max(2k,A)`$. It bounds the sum of their discarded logarithms by

~~~math
 O_B\bigl(dk\ln(2dk)+dk^2+dA^2\ln(2dA)+dA^3\bigr)
       = O_B\bigl(dT^{3/4}+dT^{1/2}\ln(3d)\bigr).
~~~

Division by $`\eta(T-1)/4`$ shows that $`O_B(d)`$ indices lose more than $`\eta(q-1)/4`$. Discard also the $`O_B(d/\ln T)`$ indices with $`q\mid P(1)`$, which include all $`q\mid C_q`$. At every remaining good index, $`|\ln C'_q/(q-1)-H|\le\eta/2`$. Rounding down the prime weights in (3) costs at most $`\ln C'_q/(d(q-1))=O_B(1/d)`$. Thus $`|s_q-H|\le\eta`$ outside $`O_B(d)`$ orders. Since the ratio of the largest $`L_q`$ to the smallest is bounded, these exceptional indices carry an $`O_B(1/\ln d)`$ fraction of the total degree. This proves (1). [Finite bound for all removed prime powers](separating-small-powers-in-the-frobenius-cosets-of-prime-order-resultants.md#a-finite-bound-for-the-discarded-factors)

In a half-open sector of angular width $`2\pi\beta`$, factor $`q`$ contributes $`\beta L_q+O(1)`$ zeros. Summing this discrepancy of at most one per factor for both the exceptional and the full set shows that the fraction violating (1) inside the sector is

~~~math
                  O_B\!\left(\frac1{\ln d}+\frac1{\beta dT^2}\right)
~~~

whenever $`\beta dT^2\to\infty`$, uniformly in its direction.

## One real value for each candidate

Write $`D_P=\sum_{q\in Q}L_q`$ and $`R_d=t/(1+\eta)^2`$. Evaluate

~~~math
 J_t(P)=\left.\frac{Y\,\partial_Y Z_P(Y,z_*)}{D_P Z_P(Y,z_*)}
               \right|_{Y=R_d}
     =\sum_{q\in Q}\frac{L_q}{D_P}
               \frac1{1+\exp(L_q(s_q-\ln R_d))}.                       \tag{4}
~~~

The denominator is positive at this argument and $`0<J_t(P)<1`$ for sufficiently large $`d`$. At algebraic $`t`$ the value is real algebraic because $`\eta`$ is rational and the specialization $`Z_P(Y,z_*)`$ has rational coefficients. For all sufficiently large degrees,

~~~math
 \begin{aligned}
 H\ge\ln t &\quad\Longrightarrow\quad J_t(P)=O_B(1/\ln d),
 \\ H\le\ln t-4\eta &\quad\Longrightarrow\quad 1-J_t(P)=O_B(1/\ln d).
 \end{aligned}                                                          \tag{5}
~~~

In the first case every good log radius exceeds $`\ln R_d`$ by at least $`2\ln(1+\eta)-\eta\ge\eta/2`$. In the second case it lies below $`\ln R_d`$ by at least $`3\eta-2\ln(1+\eta)\ge\eta`$. Its contribution to the respective error is at most $`\exp(-\eta\min_q L_q/2)`$ times its weight. Equation (1) bounds the exceptional weight. Replacing the last factor of (4) by the strict inside-disk indicator proves the zero-count assertions, also within the sectors above.

Let $`J_t[D,2D]`$ be the maximum over the indicated degrees and ceiling, with value zero for an empty family. There are finitely many polynomials in each band since $`\|P\|_1\le2^{\deg P}e^B`$. Then

~~~math
 \lim_{D\to\infty}J_t[D,2D]=
 \begin{cases}
 0,& M(P)\ge t\text{ for every nontorsion algebraic unit},
 \\ 1,& M(P)\lt t\text{ for some nontorsion algebraic unit}.
 \end{cases}                                                            \tag{6}
~~~

Only the second case needs a supply of degrees. Fix a violating unit $`\alpha`$ with minimal polynomial $`P_0`$ of degree $`e`$. For every sufficiently large odd prime $`l`$, the polynomial $`P_0(X^l)`$ is irreducible of degree $`el`$ and measure $`M(P_0)`$. Indeed, a proper monic factor of $`X^l-\alpha`$ over $`K=\mathbb Q(\alpha)`$ of degree $`r`$ would give, by multiplying its roots, an element $`c\in K`$ with $`c^l=\alpha^r`$ and $`1\le r<l`$. Bézout's identity would make $`\alpha`$ an $`l`$th power in $`K`$. This occurs for only finitely many $`l`$, since the roots in $`K`$ would have bounded degree and distinct positive heights $`h(\alpha)/l`$, contrary to bounded-height finiteness. The tower law proves irreducibility, and taking preimages under $`X\mapsto X^l`$ preserves Mahler measure. A prime $`l\in[D/e,2D/e]`$ exists for every sufficiently large $`D`$. The fixed strict deficit then exceeds $`4\eta`$ eventually, proving (6). [Prime radical construction](a-weighted-sum-of-short-residual-orders-at-a-prime-multiplier.md)

At the degree-ten benchmark measure $`\tau`$, proving $`J_\tau[D,2D]\le1-\delta`$ for one fixed $`\delta>0`$ on any unbounded sequence of degree bands would exclude a first drop. The same bound at any one $`t>1`$ would prove a positive gap. The modular transformation fixes the evaluation point and the radius formula. The resultant estimates locate the zeros relative to each individual measure. A bound keeping the maxima in (6) away from one independently of the measure remains open. [Connection with the first dyadic loss](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)
