# How closely the ordinary score series satisfies the level-two Hecke equation

For the minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[m]}`$ denote the monic polynomial with its roots raised to the power $`m`$ with multiplicity. Use the sum of absolute coefficients as the norm and put

~~~math
 G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1,\qquad
 g_m=\ln G_m,\qquad h=\inf_P\ln M(P),\qquad
 B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m}.
~~~

With $`q=e^{2\pi iz}`$, replacing $`g_m`$ by $`m`$ and adding $`1/24`$ gives the holomorphic weight-two Eisenstein series $`E=(2E_2(2z)-E_2(z))/24`$ on $`\Gamma_0(2)`$. Its Hecke equation at three is $`T_3E=4E`$. Apply the same operator to the actual series and measure its relative error,

~~~math
 D(X)=\left.\frac{4B-T_3B}{B}\right|_{q=e^{-1/X}},\qquad X\ge1.
~~~

**Theorem.** These errors are positive and their sum through the first $`J`$ dyadic scales is $`O(\ln(2+J))`$ unconditionally. Two sharper statements distinguish the arithmetic questions.

1. A uniform positive gap holds exactly when $`\sum_{j\ge0}D(2^j)<\infty`$. For example $`D(2^j)=O(j^{-1-\epsilon})`$ for one $`\epsilon>0`$ would suffice.
2. Let $`\lambda=\ln M(P_0)`$ for the degree-ten Lehmer polynomial and put $`A(X)=\pi^2\lambda X D(X)/(16(\ln2)^2)`$. If the benchmark persists, $`A(X)`$ has a limit in $`[11,16)`$. After a first drop, $`\liminf_{X\to\infty}A(X)\ge56`$. An upper bound strictly below 56 along one unbounded sequence would exclude every first drop.

The logarithmic upper bound leaves both arithmetic questions open. For each fixed positive tolerance, only $`O(\ln(2+J))`$ of the scales $`j<J`$ exceed it, even if the gap is zero. [Weight-two Eisenstein series and Hecke eigenvalues, Stein](https://wstein.org/books/modform/modform/eisenstein.html) · [First-drop comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## A positive expression for the error

Let $`L(q)=\sum_m g_m q^m/(1-q^m)`$ and $`V_2 f(q)=f(q^2)`$. Then $`B=(I-2V_2)L`$. At positive index $`n`$, $`T_3`$ sends the coefficients $`b_n`$ to $`b_{3n}+3b_{n/3}`$, using zero at noninteger indices. It commutes with $`V_2`$. In $`(4I-T_3)L`$ the coefficient at $`n`$ is the sum of $`v_m=3g_m-g_{3m}`$ over $`m\mid n`$ with $`3\nmid n/m`$, by cancellation of the divisor sums at $`n,3n,n/3`$. Writing $`k(s)=1/(e^s+1)`$ and $`K(s)=k(s)-k(3s)`$ therefore gives

~~~math
 D(X)=\frac{\sum_{m\ge1}v_m K(m/X)}{\sum_{m\ge1}g_m k(m/X)}.              \tag{1}
~~~

For any winner of degree $`d_m`$ at $`m`$, testing it at $`3m`$ gives $`v_m\ge2d_m\ln2`$. The norm at $`3m`$ is at most the cube of the norm at $`m`$ by multiplying three rotations of the polynomial by cube roots of unity. Since $`0<K(s)<k(s)`$ for $`s>0`$, (1) gives $`0<D(X)<3`$. [Divisor cancellation and the score inequality](hecke-averages-of-the-minimum-scores-and-the-radius-of-their-generating-function.md#convergence-to-a-modular-form)

## Summing the relative errors

Set $`H_P=\ln M(P)`$ and $`r(Y)=\min_P(H_P+(\deg P)\ln2/Y)`$ for $`Y>0`$. Bounded degree and measure bound each integer coefficient, giving attainment at each $`Y`$. The norm bounds $`M(P)^m\le\|P^{[m]}\|_1\le2^{\deg P}M(P)^m`$ give

~~~math
 m r(m)\le g_m\le m r(m/2),\qquad r(Y)\downarrow h,\qquad
 r(Y)/2\le r(2Y)\le r(Y).
~~~

More generally $`r(a)/r(b)\le b/a`$ for $`a\le b`$ by testing a minimizer at $`b`$. At $`X=2^j`$ the denominator of (1) is comparable to $`X^2r(X)`$ with absolute constants. For the lower bound keep $`X\le m<2X`$. For the upper bound use $`g_m\le\max(2X,m)r(X)`$ and the exponential decay of $`k`$.

For $`4X\le m<8X`$ a winner has $`H_P\le g_m/m\le r(2X)`$. The definition of $`r(X)`$ gives $`d_m\ln2\ge X(r(X)-r(2X))`$. The kernel $`K`$ has a positive minimum on $`[4,8]`$. Keeping these terms in (1) gives $`D(X)\gg1-r(2X)/r(X)\gg\ln(r(X)/r(2X))`$.

For the reverse comparison write $`r_i=r(2^i)`$ and $`a_i=\ln(r_i/r_{i+1})\in[0,\ln2]`$, allowing $`i=-1`$. At $`Y=2^i\le m<2Y`$ one has

~~~math
 v_m\le3m(r(m/2)-r(3m))\le3m r_{i-1}\sum_{s=i-1}^{i+2}a_s.
~~~

For $`i\le j`$, $`K(m/X)\ll m/X`$ and $`r_{i-1}/r_j\le2X/Y`$. The contribution of this block to (1) is at most an absolute constant times $`2^{-2(j-i)}\sum_{s=i-1}^{i+2}a_s`$. For $`i>j`$ the same bound holds with weight $`2^{2(i-j)}\exp(-2^{i-j})`$, using $`r_{i-1}\le r_j`$. These weights are summable with finite first moment. On summing over $`0\le j<J`$, the contribution from indices $`s\ge J`$ is bounded by an absolute constant since $`a_s\le\ln2`$. We obtain absolute constants $`c,C>0`$ such that

~~~math
 c\ln\frac{r(1)}{r(2^J)}
 \le\sum_{0\le j\lt J}D(2^j)
 \le C\left(1+\ln\frac{r(1)}{r(2^J)}\right).                           \tag{2}
~~~

This proves the summability criterion whether or not a unit attains the infimum. A minimizer of $`r(2^J)`$ has degree $`O(2^J)`$ by comparison to a fixed unit. Voutier's degree-height bound gives $`r(2^J)\gg(\ln J/J)^3`$ for large $`J`$, using bounded-degree finiteness at small degrees. Equation (2) gives the unconditional logarithmic bound. [Voutier's lower bound](https://arxiv.org/abs/1211.3110)

## The normalization for the first drop

The score bounds give $`g_m/m\to h`$. Riemann summation against $`s k(s)`$ shows that the denominator of (1) divided by $`X^2`$ tends to $`h\pi^2/12`$. Here $`\int_0^\infty s k(s)\,ds=\pi^2/12`$ and $`\int_0^\infty K(s)\,ds=(2/3)\ln2`$, by integration of the exponential series or direct substitution.

If the benchmark persists, $`h=\lambda`$ and for large $`m`$ one has $`g_m-m\lambda=f(m\theta)+O(\rho^m)`$ for $`0<\rho<1`$. The four unit-root arguments $`\theta`$ of the benchmark generate a dense rotation of a four-torus. The continuous function $`f`$ has Haar mean $`C_0\in[11\ln2,16\ln2)`$ by the coefficient-norm integral for the benchmark. Both $`m\theta`$ and $`3m\theta`$ are equidistributed there, so $`v_m`$ has Cesàro mean $`2C_0`$. Partial summation against $`K(m/X)`$ gives numerator $`X(2C_0)(2\ln2/3)+o(X)`$. Hence $`A(X)\to C_0/\ln2`$. [Torus integral and its bounds](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#the-degree-ten-value)

If any unit beats the benchmark, its score is below $`\exp(\lambda m)`$ at all sufficiently large ordinary widths. Every subsequent winner has log measure below $`\lambda`$ and degree at least 56 by the low-degree census used in the first-drop comparison. Thus $`v_m\ge112\ln2`$ eventually, and the numerator divided by $`X`$ has lower limit at least $`112(\ln2)(2\ln2/3)`$. If $`h>0`$ this gives $`\liminf A(X)\ge56\lambda/h`$. If $`h=0`$ the normalized denominator tends to zero and $`A(X)\to\infty`$. [Degree census and its use in the first-drop comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## Analytic continuation of the character twists

For every nonprincipal Dirichlet character $`\chi`$, the Dirichlet series formed from the Fourier coefficients of $`(4I-T_3)B`$, twisted by $`\chi`$, extends holomorphically to $`\Re s>8/5`$. This holds unconditionally. In the untwisted series, meromorphic continuation across the single real point $`s=2`$ would prove a positive gap.

Put $`F(x)=xr(x)`$. The mean estimate for the difference between the powered coefficient norm and the lower envelope gives

~~~math
 \sum_{M\le m\lt 2M}|v_m-(3F(m)-F(3m))|
      \ll M^{8/5}(\ln(2M))^{4/5}.
~~~

Indeed $`g_m-F(m)\ge0`$ and the same interval estimate applies at $`3m`$ by enlarging to the full interval from $`3M`$ to $`6M`$. [Power saving for the phase error, (1)](a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md#estimating-all-the-switching-minima-on-a-dyadic-interval)

The function $`F`$ is nondecreasing and $`F(x)=O(x)`$ for $`x\ge1`$. Both $`F(m)`$ and $`F(3m)`$ have total variation $`O(M)`$ on this interval. A nonprincipal character has bounded partial sums by periodicity and its zero mean over one period. Partial summation gives $`\sum_{m\le X}\chi(m)v_m=O_\chi(X^{8/5}(\ln(2X))^{4/5})`$. Hence $`V_\chi(s)=\sum_m\chi(m)v_m m^{-s}`$ is holomorphic in the stated half-plane. The same partial-sum estimate holds for the weights $`e^{2\pi i m\theta}`$ at every fixed $`\theta\notin\mathbb Z`$ by the geometric-sum formula.

For the twist of the full Fourier series, the divisor identity proving (1) gives at first for $`\Re s>2`$

~~~math
 \sum_{n\ge1}\frac{\chi(n)[q^n](4I-T_3)B}{n^s}
 =(1-2^{1-s}\chi(2))(1-3^{-s}\chi(3))L(s,\chi)V_\chi(s).
~~~

The ordinary character $`L`$-series converges absolutely throughout $`\Re s>8/5`$. This proves the continuation. For the untwisted series the factors preceding $`V(s)=\sum_m v_m m^{-s}`$ are regular and nonzero near 2. The same envelope comparison gives

~~~math
 \sum_{m\ge M}\frac{v_m}{m^2}
 =3\int_M^{3M}\frac{r(x)-h}{x}\,dx
  +O\!\left(M^{-2/5}(\ln(2M))^{4/5}\right).
~~~

The error is summed on dyadic intervals. For the envelope term use $`3F(m)-F(3m)=3m(r(m)-r(3m))`$. Replacing the sums of $`(r(m)-h)/m`$ and $`(r(3m)-h)/m`$ by integrals on a finite interval costs $`O(1/M)`$ by monotonicity. Their difference telescopes, and the terminal interval tends to zero. Thus $`V(2)<\infty`$. If $`h=0`$, the degree-height bound makes this tail $`\gg(\ln\ln M/\ln M)^3`$, excluding convergence at any real $`s<2`$. Landau's theorem gives a singularity at 2 for the nonnegative series $`V`$. Its finite value there excludes a pole. The untwisted continuation needed to finish this argument is open. [Landau's theorem on the real abscissa](https://www.math.lmu.de/~forster/v/ann/annth_06.pdf#page=6) · [Degree approximation and the Hecke series at two](the-abscissa-and-hecke-radius-of-the-unrestricted-score-defects.md)
