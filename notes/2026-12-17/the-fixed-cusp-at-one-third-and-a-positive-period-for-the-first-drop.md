# A fixed cusp and a positive period for the first score below a threshold

Let $`1<t\le6/5`$. For each $`m\ge1`$ let $`G_m`$ be the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The powered polynomial retains multiplicities, and the norm sums the absolute coefficients. Define

~~~math
 c_m=\mathbf1_{G_m\ge t^m},\quad J_t=\{1\}\cup\{m:c_m=1,\ c_{2m}=0\},\quad
 A_t(z)=\sum_{m\in J_t}\theta(mz),\quad
 \theta(z)=\sum_{v\in\mathbb Z}q^{v^2},\quad q=e^{2\pi iz}.
~~~

The threshold holds when every nontorsion unit has Mahler measure at least $`t`$. The series $`A_t`$ is holomorphic of weight one half on $`\Gamma_1(4\mathop{\mathrm{lcm}}J_t)`$ with the theta multiplier. The following test uses the same prime three and rational cusp $`1/3`$ for every threshold. [Theta transformation and level](common-square-frequencies-at-the-two-cusps-of-the-first-drop-series.md)

## A period with an absolute separation

On Fourier expansions put $`U_3(\sum b_nq^n)=\sum b_{3n}q^n`$ and $`V_3 f(z)=f(3z)`$. Define $`F_t=(U_3-V_3)A_t`$ and

~~~math
 \mathcal P(t)=\frac{3\pi}{8\zeta(2)}\int_0^\infty F_t(iy)\,dy .
~~~

**Theorem.** If the threshold holds, $`F_t=0`$ and $`\mathcal P(t)=0`$. If the threshold fails, then

~~~math
  \frac1{16}<\mathcal P(t)=\sum_{\substack{m\in J_t\\3\mid m}}\frac1m<\frac43. \tag{1}
~~~

If the first omitted width $`M=\min\{m:G_m<t^m\}`$ tends to infinity, then $`\liminf\mathcal P(t)\ge(\ln2)/6`$. Every fixed Fourier coefficient of $`F_t`$ eventually vanishes as $`t\downarrow1`$ under either outcome. A positive gap is equivalent to uniform convergence at $`s=1`$ of the series $`\sum_{n\ge1}[q^n]F_t\,n^{-s}`$ over $`t`$ in some interval $`(1,1+\delta)`$, $`0<\delta\le1/5`$. Already $`\liminf_{t\downarrow1}\mathcal P(t)<(\ln2)/6`$ would prove a gap. For the sharp degree-ten threshold the single inequality $`\mathcal P(t)\le1/16`$ suffices.

For a candidate of degree $`d`$ the score lies between $`2^dM(P)^m`$ and $`4^dM(P)^m`$. Thus all bits equal one when the threshold holds. A unit below $`t`$ makes all sufficiently late bits zero. A winner at the first omission satisfies $`M(\ln t-\ln M(P))>d\ln2`$, so it also makes every width at least $`2M`$ fail. Each odd $`j<M`$ supplies a distinct element $`2^k j\in J_t`$ by following doublings to the first omitted bit. Every element of $`J_t`$ other than the adjoined one lies in $`[M/2,2M)`$. Also $`G_m\ge12`$ because the degree is at least two, and a monic unit polynomial of coefficient norm two has only roots of unity. Thus $`M\ge14`$ and $`M>\ln12/\ln t`$ whenever it exists. [Score bounds and threshold bits](common-square-frequencies-at-the-two-cusps-of-the-first-drop-series.md#why-the-supports-separate)

If $`3\nmid m`$, extracting the indices divisible by three forces $`3\mid v`$ in $`mv^2`$, so $`U_3\theta(mz)=\theta(3mz)`$. If $`3\mid m`$, every index survives. Subtraction gives a series with nonnegative coefficients and zero constant term,

~~~math
 F_t(z)=\sum_{\substack{m\in J_t\\3\mid m}}
              \ \sum_{\substack{v\in\mathbb Z\\3\nmid v}}q^{(m/3)v^2}. \tag{2}
~~~

Termwise integration follows by positivity. Summing $`v^{-2}`$ over nonzero integers prime to three gives $`2(1-3^{-2})\zeta(2)`$, proving both convergence and the normalization in (1). There are $`\lfloor(M+2)/6\rfloor>M/8`$ positive odd multiples of three below $`M`$ for $`M\ge14`$. Each supplies a distinct summand greater than $`1/(2M)`$. There are fewer than $`2M/3`$ positive multiples of three below $`2M`$, and each active reciprocal is at most $`2/M`$.

For the asymptotic bound take $`M/2^k\le j<M/2^{k-1}`$ with $`k\ge1`$ fixed and $`j\equiv3\bmod6`$. Its active multiple is at most $`2^k j`$. This interval contributes at least $`2^{-k}\sum_j1/j`$, which tends to $`2^{-k}(\ln2)/6`$. Sum over any fixed number of disjoint intervals, then let that number increase. Each index in (2) is at least $`M/6`$. If there is no positive gap, then every $`t>1`$ in the specified range has an omission, and $`M\to\infty`$ as $`t\downarrow1`$. Thus every finite prefix vanishes while (1) bounds the total $`1/n`$ mass away from zero. A positive gap gives an interval where $`F_t`$ vanishes identically. For comparison, the series converges uniformly for each real $`s>1`$ over the entire threshold range. Equation (2) bounds its total on a drop by $`O_s(M^{1-s})`$, and bounded widths leave only finitely many possible sets $`J_t`$.

For comparison take artificial bits $`c_m=\mathbf1_{m<B}`$ with integer $`B\to\infty`$. The associated forms have the same theta transformation laws and (2) still has nonnegative coefficients. Now $`J=\{1\}\cup\{m:B/2\le m<B\}`$, so the period tends to $`(\ln2)/3`$ by summing the reciprocals of multiples of three in that interval. This example realizes a loss of uniform convergence at $`s=1`$ within the same class of modular forms. Proving uniformity for the actual series requires information about the minimizing polynomials.

## What the fixed cusp measures

The real part of the expansion at $`1/3`$ gives

~~~math
 C(t)=\lim_{y\downarrow0}\sqrt{2y}\,\Re A_t(1/3+iy)
     =\sum_{\substack{m\in J_t\\3\mid m}}\frac1{\sqrt m}. \tag{3}
~~~

For $`3\mid m`$ the summand is $`\theta(imy)`$. Otherwise its real part is $`(3\theta(9imy)-\theta(imy))/2`$, since the nonzero squares modulo three equal one. Jacobi inversion gives $`\sqrt{2y}\,\theta(imy)\to m^{-1/2}`$, and the two leading terms in the latter combination cancel. For fixed $`t`$ the sum is finite. [Jacobi's imaginary transformation](https://dlmf.nist.gov/20.7.E32)

When the threshold fails, the same count, and integration of the decreasing function $`u^{-1/2}`$ for the upper bound, give

~~~math
 \frac{\sqrt M}{8\sqrt2}\lt C(t)\le\frac{2\sqrt{2M}}{3}. \tag{4}
~~~

Even a polynomial upper bound $`C(t_j)=O((\ln t_j)^{-K})`$ for one fixed $`K>0`$ and one sequence $`t_j\downarrow1`$ would prove a positive gap. Indeed put $`u=\ln t`$. Under the zero-gap alternative a winner at $`M`$ has $`\ln M(P)<u`$ and $`M>d\ln2/u`$. Its degree $`d`$ tends to infinity, since bounded degree and bounded measure bound each integer coefficient. Dobrowolski's estimate gives $`u\gg(\ln\ln d/\ln d)^3`$, hence $`\ln d\gg u^{-1/3}`$ for small $`u`$. By (4), $`C(t)`$ then exceeds every fixed power of $`1/u`$. [Dobrowolski's bound in Smyth's survey, §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

The remaining arithmetic estimate is uniform control of the $`1/n`$ tail in (2), or a slow-growth bound for the cusp coefficient in (3). The identities alone also allow positive mass to move to arbitrarily high Fourier indices.
