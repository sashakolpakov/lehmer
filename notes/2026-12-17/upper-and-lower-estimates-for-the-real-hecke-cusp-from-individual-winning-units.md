# Upper and lower estimates for the real Hecke cusp from individual winning units

Let $`G_m`$ be the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. Here $`P^{[m]}`$ raises the roots to their $`m`$th powers with multiplicity. Put $`g_m=\ln G_m`$, $`u_m=2g_m-g_{2m}`$, and $`h=\inf_P\ln M(P)`$. The normalized real-cusp average of the weight-two Hecke difference at two is

~~~math
 R(t)=\frac{\sum_{m\ge1}u_m W(mt)}{Z(t)},\qquad
 W(s)=\frac1{2\sinh s},\qquad Z(t)=\sum_{m\ge1}W(mt)\sim\frac{\ln(1/t)}{2t}.
~~~

Indeed $`W(s)=\sum_{k\ge1,\ k\ {\rm odd}}e^{-ks}`$. For a bounded sequence of such averages as $`t\downarrow0`$, the measure infimum is attained. The following result allows unbounded averages when testing for a positive gap. [Real Hecke cusp and its finite limit criterion](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md) · [Earlier dyadic-defect cusp limit](../2026-12-15/the-cusp-limit-of-the-dyadic-defect-of-the-score.md)

**Theorem.** If $`h=0`$, then along the dyadic scales,

~~~math
 \limsup_{j\to\infty}
 \frac{t(\ln(1/t))^5}{(\ln\ln(1/t))^3}R(t)\bigg|_{t=2^{-j}}
 \ \ge\ \frac{3\ln2}{16}\ln\coth(1/2)>0.                                \tag{1}
~~~

In particular an upper bound $`R(1/X)=O(X/(\ln X)^5)`$ at every sufficiently large dyadic $`X`$ proves a positive gap. Any power saving $`R(1/X)=O(X^{1-\eta})`$ for fixed $`\eta>0`$ also suffices. No such upper bound on the unrestricted cusp has been proved.

There is an unconditional upper estimate using a single winning polynomial. For $`X\ge2`$ take $`L=\lceil16X\ln(2X)\rceil`$ and any actual winner $`Q`$ at width $`L`$, of degree $`D`$. With absolute implied constants,

~~~math
 \begin{aligned}
 R(1/X)&\le4D\ln2+O(X^{-1}),
 \\ R(1/X)&\le2D\ln2+
 O\!\left(\ln(2D)+\sqrt{D\ln(2DL)\ln(2D)\ln(2X)}+X^{-1}\right).
 \end{aligned}                                                           \tag{2}
~~~

In particular the second estimate gives $`R(1/X)\le(2\ln2+o(1))D`$ whenever $`D/((\ln L)^2\ln(2D))\to\infty`$.

## A decrease that forces high degrees at all later widths

For real $`M\ge1`$ consider the lower envelope

~~~math
 r(M)=\min_P\left(H_P+\frac{d_P\ln2}{M}\right),\qquad
 H_P=\ln M(P),\quad d_P=\deg P .
~~~

A fixed competitor bounds the degrees and measures required in the minimum. The bounded coefficient box then gives attainment at each $`M`$. One has $`r(M)\downarrow h`$. For all $`P`$ the log score at width $`m`$ is in $`[mH_P+d_P\ln2,mH_P+2d_P\ln2]`$. Consequently if $`P`$ wins at an ordinary width $`m\ge4M`$, then

~~~math
 H_P\le g_m/m\le r(m/2)\le r(2M),\qquad
 d_P\ln2\ge M\big(r(M)-r(2M)\big).                                      \tag{3}
~~~

This estimate passes a decrease of the envelope to every subsequent ordinary width beyond $`4M`$, including ties between winners. The score-doubling bound $`u_m\ge d_P\ln2`$ follows by testing the same winner at $`2m`$ and using $`\|P^{[2m]}\|_1\le\|P^{[m]}\|_1^2`$. [Earlier dyadic envelope test](../2026-12-16/partition-coefficients-at-the-first-drop-of-the-score.md#a-dyadic-coefficient-test-for-a-positive-gap)

A minimizer of $`r(M)`$ has degree $`O(M)`$ by comparison to a fixed polynomial. Voutier's bound $`H_P>\tfrac14(\ln\ln d_P/\ln d_P)^3`$ in large degree, eventual decrease of the expression in parentheses, and the positive lower bound on measure at bounded degree yield

~~~math
 \liminf_{M\to\infty}r(M)\left(\frac{\ln M}{\ln\ln M}\right)^3\ge\frac14.
~~~

If $`h=0`$, the tail sum of $`r(2^j)-r(2^{j+1})`$ from $`j=k`$ onward is $`r(2^k)`$. Since $`\sum_{j\ge k}(\ln j)^3/j^4\sim(\ln k)^3/(3k^3)`$, it follows that

~~~math
 \limsup_{M=2^j\to\infty}
 \frac{(\ln M)^4}{(\ln\ln M)^3}\big(r(M)-r(2M)\big)\ge\frac{3\ln2}{4}.
                                                                            \tag{4}
~~~

This step uses the lower bound on the tail at every starting index. [Voutier's lower bound for heights](https://arxiv.org/abs/1211.3110)

Take $`t=1/(4M)`$. The total unnormalized cusp weight at $`m\ge4M`$ is asymptotic to $`t^{-1}J`$ by Riemann summation, where $`J=\int_1^\infty W(y)\,dy=\tfrac12\ln\coth(1/2)`$. Thus this tail carries a fraction $`(2J+o(1))/\ln(4M)`$ of the mass. Substituting the constant lower bound from (3) throughout the tail, and applying (4), proves (1).

## Estimating the average from one later winner

Fix $`Q`$ and $`L`$ as in (2), and write $`H=\ln M(Q)`$. For $`m\le L/4`$ let $`P`$ win at $`2m`$, with degree $`d`$ and log measure $`H_P`$. Test $`P`$ at width $`L`$ and compare with the lower score bound on $`Q`$ there. This gives $`L(H-H_P)\le(2d-D)\ln2`$. Set $`E_m(Q)=\ln\|Q^{[m]}\|_1-mH`$. Testing $`Q`$ at $`m`$ therefore gives

~~~math
 u_m\le2D\ln2+2E_m(Q)+(4m/L-1)d\ln2-(2m/L)D\ln2
      \le2D\ln2+2E_m(Q).                                                  \tag{5}
~~~

The bound $`0\le E_m(Q)\le D\ln2`$ suffices for the first line of (2). Indeed $`u_m\ll m+1`$ by testing a fixed competitor at $`m`$. At $`m>L/4`$ the kernel is $`O(e^{-m/X})`$, so after division by $`Z(1/X)\asymp X\ln(2X)`$ that entire tail contributes $`O(X^{-1})`$.

For the second bound use $`c_m=W(m/X)/Z(1/X)`$ for $`m\le L/4`$ and zero otherwise. The discriminant estimate for angular moments of one integer polynomial gives

~~~math
 \sum_m c_m E_m(Q)\le
 1+\tfrac12\ln(D+1)
 +\sqrt{D(2H+1+\ln(2DL))\ln(2D)
                     \sum_{m,n}c_m c_n\gcd(m,n)} .
~~~

The weights have sum at most one. Also $`H=O(1)`$ by the score comparison at $`L`$ with a fixed unit. Since $`c_m\ll1/(m\ln(2X))`$, the identity $`\gcd(m,n)=\sum_{k\mid m,\ k\mid n}\varphi(k)`$ gives

~~~math
 \sum_{m,n}c_m c_n\gcd(m,n)
 \ll\frac1{(\ln(2X))^2}
 \sum_{k\le L}\frac{\varphi(k)}{k^2}
             \left(\sum_{j\le L/k}\frac1j\right)^2
 \ll \ln(2X).
~~~

Here $`\ln(2L)\asymp\ln(2X)`$. Insert this estimate into (5), average and include the exponential tail to prove (2). [Discriminant and gcd bound for nonnegative weights, (5)](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md#a-finite-gcd-bound-and-relative-accuracy-near-the-square-root-of-the-degree)

## The critical Dirichlet sum and a bound along one sequence of cusp tails

The positive Dirichlet sum $`\sum_m u_m/m^2`$ converges unconditionally. More precisely for every integer $`M\ge2`$,

~~~math
 \frac{r(M)-h}{8}\le\sum_{m\ge4M}\frac{u_m}{m^2}
       \le\sum_{m\ge M}\frac{u_m}{m^2}\le12\big(r(M/2)-h\big).             \tag{6}
~~~

For the upper bound, $`mr(m)\le g_m\le mr(m/2)`$ gives
$`u_m\le2m(r(m/2)-r(2m))`$. In a block $`B\le m<2B`$ with integer $`B\ge1`$, summing $`1/m`$ costs at most two, so the contribution to the Dirichlet sum is at most $`4(r(B/2)-r(4B))`$. On summing over $`B=2^jM`$ the differences telescope with multiplicity at most three. For the lower bound use (3) in the disjoint blocks $`4B\le m<8B`$ for the same $`B`$. Each block contributes at least $`(r(B)-r(2B))/8`$ because $`\sum_{m=4B}^{8B-1}m^{-2}\ge1/(8B)`$. This proves (6).

If $`h=0`$, (6) and the lower bound on $`r(M)`$ show that the Dirichlet series $`\sum_m u_m/m^s`$ has abscissa of convergence exactly two. Convergence at any real $`s<2`$ would bound the critical tail by $`O(M^{s-2})`$. Moreover

~~~math
 \sum_{m\ge16}\frac{u_m(\ln m)^3}{m^2(\ln\ln m)^4}=+\infty
 \qquad(h=0).                                                              \tag{7}
~~~

Indeed the critical tail from $`x`$ is $`\gg (\ln\ln x/\ln x)^3`$ for all large $`x`$ by (6), using $`M=\lceil x/4\rceil`$. The derivative of $`(\ln x)^3/(\ln\ln x)^4`$ is asymptotic to $`3(\ln x)^2/(x(\ln\ln x)^4)`$. Integrating this derivative against the positive tail diverges like $`\int dx/(x\ln x\ln\ln x)`$. In particular boundedness of the third derivative of this Dirichlet series on the real side $`s\downarrow2`$ suffices for a positive gap.

The ordinary-width cusp itself satisfies the unconditional integrability estimate

~~~math
 \int_0^{1/2}\ln(1/t) R(t)\,dt<\infty .
~~~

In fact Tonelli and $`\int_0^\infty yW(y)\,dy=\sum_{k\ {\rm odd}}k^{-2}=\pi^2/8`$ give
$`\int_0^\infty tZ(t)R(t)\,dt=(\pi^2/8)\sum_m u_m/m^2`$.
For $`I_4=\int_0^4 yW(y)\,dy`$, keeping only $`m\ge4M`$ gives the finite-scale certificate

~~~math
 h\ge r(M)-\frac{8}{I_4}\int_0^{1/M} tZ(t)R(t)\,dt .                     \tag{8}
~~~

Consequently if $`h=0`$ then

~~~math
 \liminf_{M\to\infty}\left(\frac{\ln M}{\ln\ln M}\right)^3
             \int_0^{1/M}\ln(1/t)R(t)\,dt\ge\frac{I_4}{16}.
~~~

Here $`tZ(t)\sim\tfrac12\ln(1/t)`$ uniformly for $`0\lt t\le1/M`$ as $`M\to\infty`$. A strictly smaller normalized cumulative mass along even one sequence of shrinking intervals proves a positive gap.
