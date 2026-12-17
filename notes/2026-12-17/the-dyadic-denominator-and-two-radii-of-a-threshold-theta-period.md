# The dyadic denominator and two radii of a threshold theta period

A rational period of a unary theta series determines the first power of two at which the minimum score falls below a prescribed exponential threshold. The exponent of two in its reduced denominator gives that width exactly. The Fourier coefficients of the same form at powers of two give an independent reading.

Fix $`1<t\le6/5`$. For a monic minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[m]}`$ have the $`m`$th powers of the roots of $`P`$, with multiplicity. Write $`M(P)`$ for its Mahler measure and $`\|P\|_1`$ for the sum of its absolute coefficients. Define

~~~math
 G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1,\qquad c_m=\mathbf1_{G_m\ge t^m},
 \qquad I_t=\{m:c_m=1,\ c_{2m}=0\},\qquad J_t=\{1\}\cup I_t .
~~~

The score of a degree-$`d`$ candidate lies between $`2^d M(P)^m`$ and $`4^d M(P)^m`$. Thus if $`M(P)\ge t`$ for every candidate, all bits are one and $`I_t`$ is empty. If a candidate has $`M(P)<t`$, its upper estimate makes all sufficiently late bits zero, so $`I_t`$ is finite in either case. Since every candidate has degree at least two and its powered polynomial is monic with constant coefficient of modulus one, $`G_1,G_2\ge8`$. In particular $`c_1=c_2=1`$ and the adjoined index one lies outside $`I_t`$. [Score bounds and the threshold theta series](common-square-frequencies-at-the-two-cusps-of-the-first-drop-series.md)

For comparison, the unmodified integer series $`\sum_m G_m q^m`$ has no integral-weight meromorphic modular model on any finite-index subgroup. The Lambert series $`\sum_m(\ln G_m)q^m/(1+q^m)`$ does have a level-two Eisenstein leading term, namely $`h(2E_2(2z)-E_2(z))/24`$ with $`h=\inf_P\ln M(P)`$. On $`|q|=e^{-1/X}`$ the supremum of their difference is $`o(X^2)`$. The period below uses the transition widths to obtain exact modularity. [Integer-series obstruction](../2026-12-16/why-the-integer-score-series-has-no-meromorphic-modular-model.md) · [Eisenstein approximation and its sharp error](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md)

## The Fourier filter and the normalization of the integral

For $`q=e^{2\pi iz}`$ set $`\theta(z)=\sum_{v\in\mathbb Z}q^{v^2}`$ and $`A_t(z)=\sum_{m\in J_t}\theta(mz)`$. Write $`U_3(\sum b_nq^n)=\sum b_{3n}q^n`$ and $`V_3 f(z)=f(3z)`$. The composite $`V_3U_3`$ retains precisely the terms with index divisible by three, including the constant. Put

~~~math
 E_t=(1-V_3U_3)(A_t-\theta),\qquad
 Q(t)=\frac{9\pi}{8\zeta(2)}\int_0^\infty E_t(iy)\,dy.
~~~

If $`3\mid m`$, every index of $`\theta(mz)`$ is divisible by three. For $`3\nmid m`$ the retained difference is $`\theta(mz)-\theta(9mz)`$. It follows that

~~~math
 E_t(z)=\sum_{\substack{m\in I_t\\3\nmid m}}
              \ \sum_{\substack{v\in\mathbb Z\\3\nmid v}}q^{mv^2},
 \qquad
 Q(t)=\sum_{\substack{m\in I_t\\3\nmid m}}\frac1m .                    \tag{1}
~~~

For the integral, each term contributes $`1/(2\pi m v^2)`$, and the sum of $`v^{-2}`$ over nonzero integers prime to three is $`2(1-3^{-2})\zeta(2)`$. Nonnegativity permits termwise integration and the finite sum over $`m`$ proves convergence. The theta differences make $`E_t`$ holomorphic of weight one half on $`\Gamma_1(36\mathop{\mathrm{lcm}}J_t)`$ with the theta multiplier. The complementary period constructed from $`U_3-V_3`$ sums the reciprocals of the active widths divisible by three. [Modularity of the theta dilations](common-square-frequencies-at-the-two-cusps-of-the-first-drop-series.md) · [Complementary period and its normalization](the-fixed-cusp-at-one-third-and-a-positive-period-for-the-first-drop.md)

## Reading the first failed dyadic width

If the threshold fails, let $`D=2^{j+1}`$ be the first power of two with $`G_D<t^D`$. Then

~~~math
 v_2(Q(t))=-j,\qquad D=2^{1-v_2(Q(t))}.                                \tag{2}
~~~

In fact a winner at $`D`$ of degree $`d`$ and log measure $`H`$ satisfies $`D(\log t-H)>d\log 2`$. For every integer $`m\ge2D`$, this gives $`mH+2d\log 2<m\log t`$. Testing that same polynomial forces $`c_m=0`$. The width $`D/2`$ belongs to $`I_t`$. The multiples of $`D/2`$ strictly below $`2D`$ are $`D/2,D,3D/2`$. The second has bit zero, and three divides the third. Thus $`D/2`$ is the unique denominator in (1) divisible by $`2^j`$. After multiplying (1) by $`2^j`$, its term is one and all other terms have positive 2-adic valuation. This proves (2). At a holding threshold both $`E_t`$ and $`Q(t)`$ vanish. An analogous valuation formula for a fixed benchmark uses the modular discriminant and a parity test at selected widths. [Critical period for the benchmark](the-critical-period-at-the-original-dyadic-first-drop.md)

There is also an exact Fourier check. A pure-power index $`2^r=mv^2`$ forces $`m`$ to be a power of two. The only power of two in $`I_t`$ is $`2^j`$. All earlier powers and their doubles pass up to $`2^j`$, while $`D`$ and all later powers fail. The two solutions for $`v`$ are prime to three whenever $`r-j`$ is even and nonnegative. Hence for each integer $`r\ge0`$, at a failing threshold,

~~~math
 [q^{2^r}]E_t=2\,\mathbf1_{\{r\ge j,\ r\equiv j\pmod2\}} .              \tag{3}
~~~

In particular the least pure-power Fourier index with nonzero coefficient is $`D/2`$.

## A complex pole and zero radius over the 2-adic numbers

Write $`H_P=\ln M(P)`$ and $`h=\inf_P H_P`$. Sample the periods at $`t_r=1+2^{-r}`$ for $`r\ge3`$ and form the ordinary generating function in the sampling index,

~~~math
 B(w)=\sum_{r\ge3}Q(t_r)w^r .
~~~

**Theorem.** If $`h>0`$, then $`B`$ is a polynomial. If $`h=0`$, then over the complex numbers

~~~math
 B(w)=\frac{2\ln2}{3}\frac{w^3}{1-w}+E(w),\qquad E\text{ entire}.
~~~

Over $`\mathbb Q_2`$ the same rational-coefficient series has radius zero. Convergence at any single nonzero 2-adic argument would therefore prove a positive gap.

There is a one-coefficient test at every $`r\ge3`$ that uses only the lower bound $`G_m\ge8`$. At a failing threshold $`t_r`$, the width $`D`$ satisfies $`D>\ln8/\ln(1+2^{-r})>2^{r+1}`$. As $`D`$ is a power of two, (2) gives $`|Q(t_r)|_2\ge2^{r+1}`$. At a holding threshold the period is zero. Thus proving $`2^rQ(1+2^{-r})\in\mathbb Z_2`$ for even one $`r`$ would certify $`M(P)\ge1+2^{-r}`$ for every candidate. The bound $`G_m\ge8`$ follows at every width from degree at least two and the two unit end coefficients of the powered polynomial.

When $`h>0`$ all sufficiently late thresholds satisfy $`t_r\le e^h`$. For the complex assertion when $`h=0`$, put $`u=\ln t`$ and $`T=\min_{H_P<u}d\ln2/(u-H_P)`$. The estimate for the actual scores places the transition widths in $`(T/2,2T]`$, with at most $`O(\eta T)`$ sites in their symmetric difference from $`(T/2,T]`$, where $`\eta+1/T=O(\exp(-c u^{-1/3}\ln(1/u)))`$. Each such site changes the sum by at most $`2/T`$. The harmonic sum on the interval restricted to $`3\nmid m`$ equals $`(2/3)\ln2+O(1/T)`$, by subtracting the multiples of three. Since $`\ln(1+2^{-r})\asymp2^{-r}`$, the coefficient error is $`O(\exp(-c' r2^{r/3}))`$. Its ordinary series is entire. [Transition-width estimate and proof of the rate](ordinary-binary-subset-counts-at-the-width-measured-by-the-ternary-cusp.md#the-transition-in-the-actual-scores)

For the 2-adic assertion choose a winner at the first failed dyadic width $`D`$ for each $`t_r`$. It satisfies $`H_P<u`$ and $`D>d\ln2/u`$. Its degree tends to infinity by bounded-degree, bounded-measure finiteness. Voutier's bound gives $`u>\tfrac14(\ln\ln d/\ln d)^3`$ for large $`d`$. First $`\ln d\gg u^{-1/3}`$, then substitution in $`\ln\ln d`$ gives $`\ln d\gg u^{-1/3}\ln(1/u)`$. The dyadic denominator formula gives $`\ln|Q(t_r)|_2\gg r2^{r/3}`$. For every nonzero $`w\in\mathbb Q_2`$, even the terms $`Q(t_r)w^r`$ grow in 2-adic absolute value. [Voutier's height bound](https://arxiv.org/abs/1211.3110)

Modularity and positivity alone allow $`\theta(2^a z)-\theta(9\cdot2^a z)`$ for arbitrarily large $`a`$. Its normalized period is $`2^{-a}`$ by the same integral. An upper bound for the dyadic denominator must use an arithmetic restriction on the actual transition widths.

## Which uniform estimate can hold

Let $`b_j=2^{-j}\ln G_{2^j}`$, let $`u_0=\ln(6/5)`$, and use ordinary Lebesgue measure in $`u`$. For all sufficiently large $`j`$,

~~~math
 \big|\{0\lt u\le u_0: |Q(e^u)|_2\ge2^j\}\big|=b_j-h .
~~~

A winner of degree $`d_m`$ gives $`G_{2m}\le 2^{-d_m}G_m^2`$ by multiplying its powered polynomial evaluated at $`T`$ and at $`-T`$ and using submultiplicativity of the coefficient norm. Thus $`b_j\downarrow h`$ by the lower score bound and by testing each fixed polynomial. Also $`h<u_0`$ by the degree-ten example. On $`b_{j+1}<u\le b_j`$, the first failed dyadic width is exactly $`2^{j+1}`$. On $`0<u\le h`$ the period vanishes. This proves the identity. The root-squaring inequality yields $`2^j(b_j-b_{j+1})\ge d_{2^j}\ln2/2`$, where $`d_m`$ is the degree of a winner at $`m`$. Consequently the integral of $`|Q(e^u)|_2`$ over every interval immediately to the right of $`h`$ inside the domain diverges, even if a unit attains $`h`$. [Degree-ten example and score comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

The weaker bound $`2^j(b_j-h)=O(1)`$ is equivalent to attainment. A polynomial attaining $`h`$ in degree $`d_0`$ bounds this expression by $`2d_0\ln2`$. Conversely, if the expression is at most $`K`$ even on an infinite subsequence, the lower score bound gives $`d_{2^j}\le K/\ln2`$ there. Those winners have bounded measure and degree, so one fixed polynomial recurs and has log measure $`h`$. By Kronecker's theorem its log measure is positive. Thus a weak $`L^1`$ bound for the 2-adic size of the periods would give a positive gap and a finite degree cutoff. Establishing that bound, or convergence of $`B`$ at a nonzero 2-adic argument, remains open.
