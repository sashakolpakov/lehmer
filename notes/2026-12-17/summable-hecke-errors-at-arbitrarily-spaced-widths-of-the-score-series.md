# Summable Hecke errors at arbitrarily spaced widths of the score series

Let $`P`$ range over the minimal polynomials of nontorsion algebraic units. Write $`H_P=\log M(P)`$, $`d_P=\deg P`$, and $`h=\inf_P H_P`$. For a positive integer $`m`$, raise each root of $`P`$ to its $`m`$th power, retaining multiplicities, to form $`P^{[m]}`$. Use the sum of the absolute coefficients as the norm. Define

~~~math
 g_m=\min_P\log\big(2^{d_P}\|P^{[m]}\|_1\big),\qquad
 B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m},\qquad
 E(q)=\sum_{m\ge1}m\frac{q^m}{1+q^m}.
~~~

For $`q=e^{2\pi iz}`$, adding $`1/24`$ to $`E`$ gives the weight-two Eisenstein series $`(2E_2(2z)-E_2(z))/24`$ on $`\Gamma_0(2)`$. At an odd prime $`p`$ its Hecke eigenvalue is $`p+1`$. On power series without constant term use $`[q^n]T_pB=[q^{pn}]B+p[q^{n/p}]B`$, with zero at nonintegral indices. [Weight-two Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html) · [Fixed-prime criterion at dyadic widths](how-closely-the-ordinary-score-series-satisfies-the-level-two-hecke-equation.md)

**Theorem.** Prescribe any real widths $`X_0\ge2`$, $`X_{j+1}\ge2X_j`$. For each $`j`$ choose an odd prime $`p_j`$ between $`X_{j+1}/X_j`$ and $`2X_{j+1}/X_j`$, and put $`q_j=e^{-1/X_j}`$. Such a prime always exists by Bertrand's postulate applied to the integer part of the ratio. For every such choice,

~~~math
 \delta_j=\frac{((p_j+1)B-T_{p_j}B)(q_j)}{p_jB(q_j)}>0,\qquad
 h>0\quad\Longleftrightarrow\quad\sum_{j\ge0}\delta_j<\infty .
 \tag{1}
~~~

For example, prescribe $`X_j=2^{2^j}`$. A bound $`\delta_j=O((1+j)^{-1-\epsilon})`$ for one $`\epsilon>0`$ along these widths would prove a positive gap. The widths can be even farther apart. Each term uses the entire generating function at one height and its indicated Hecke translate. The required summability for the actual minima remains open.

## The positive Hecke difference

Write $`k(u)=1/(e^u+1)`$, $`E_X=E(e^{-1/X})`$, and $`A(X)=B(e^{-1/X})/E_X`$. For an odd prime $`p`$ the exact identity is

~~~math
 \frac{((p+1)B-T_pB)(e^{-1/X})}{p}
 =\sum_{m\ge1}\left(g_m-\frac{g_{pm}}p\right)
                 \big(k(m/X)-k(pm/X)\big).
 \tag{2}
~~~

To see this, first use $`L(q)=\sum_m g_m q^m/(1-q^m)`$. At $`n=p^a b`$ with $`p\nmid b`$, cancellation of the divisor sums leaves $`\sum_{d\mid b}(p g_{p^a d}-g_{p^{a+1}d})`$ in $`((p+1)-T_p)L`$. Thus each $`p g_m-g_{pm}`$ is repeated at the multiples of $`m`$ with cofactor prime to $`p`$. Now apply $`I-2V_2`$, where $`V_2 f(q)=f(q^2)`$. This commutes with $`T_p`$, takes $`L`$ to $`B`$, and converts the unrestricted geometric kernel to the plus kernel in (2).

For a winning polynomial at $`m`$, multiplication of all $`p`$ rotations of $`P^{[m]}`$ by $`p`$th roots of unity gives $`P^{[pm]}(T^p)`$ up to a unit scalar. Submultiplicativity of the coefficient norm gives $`p g_m-g_{pm}\ge(p-1)d_P\log2>0`$.

## How much a single Hecke error detects

For $`y\ge1/2`$ put $`r(y)=\min_P(H_P+d_P\log2/y)`$. Extend it by $`r(1/2)`$ on $`0<y<1/2`$. The minima exist because bounded degree and measure bound the integer coefficients. The function $`r`$ decreases to $`h`$ and $`y r(y)`$ is nondecreasing. The norm bounds $`M(P)^m\le\|P^{[m]}\|_1\le2^{d_P}M(P)^m`$ give

~~~math
       r(m)\le g_m/m\le r(m/2),\qquad g_m/m\longrightarrow h .
~~~

One has $`E_X\asymp X^2`$ for $`X\ge2`$ by keeping $`X\le m\le2X`$ for the lower bound and summing $`m e^{-m/X}`$ for the upper bound. Also $`A(X)\le C r(X)`$ since $`m r(m/2)\le\max(m,2X)r(X)`$ and $`\sum_m\max(m,2X)e^{-m/X}=O(X^2)`$.

Write $`X'=pX/2`$, and let $`Q_p(X)`$ be the left side of (2) divided by $`E_X`$. Its value at step $`j`$ is $`\delta_j A(X_j)`$. For any odd prime $`p`$ and all sufficiently large $`X`$, there is an absolute $`c>0`$ such that

~~~math
                       Q_p(X)\ge c\big(r(X)-r(pX)\big).                 \tag{3}
~~~

Fix $`a\in\{1,3/2,2\}`$. Keep the integers in each of the intervals $`[4aX/5,aX)`$ and $`[aX,6aX/5]`$. In both, the kernel difference in (2) is bounded below by the positive minimum of $`k(s)-k(3s)`$ for $`4/5\le s\le12/5`$. The sum of the indices in each interval is bounded below by a fixed multiple of $`X^2`$. By the slope bounds, the differences $`g_m/m-g_{pm}/(pm)`$ on the respective intervals are at least

~~~math
                 r(aX)-r(2paX/5),\qquad r(6aX/5)-r(paX/2).
~~~

Both are nonnegative. Since $`2p/5\ge6/5`$, the corresponding intervals of decrease cover $`[aX,paX/2]`$. Thus (2) bounds $`r(aX)-r(paX/2)`$ by an absolute constant times $`Q_p(X)`$ for each of the three choices of $`a`$. The three intervals $`[aX,paX/2]`$ in turn cover $`[X,pX]`$ since $`p/2\ge3/2`$. Summing these three inequalities proves (3).

## Why the total error normalized by the Eisenstein series is finite

The reverse estimate uses a weighted sum over intervals of indices. For $`\ell\in\mathbb Z`$, put $`w_\ell=2^{2\ell}e^{-2^\ell}`$. Then

~~~math
 Q_p(X)\ \ll\ \sum_{\ell\in\mathbb Z} w_\ell
           \big(r(2^{\ell-1}X)-r(2^{\ell+2}X')\big).                  \tag{4}
~~~

To prove it, split (2) into intervals $`2^\ell X\le m<2^{\ell+1}X`$. On each interval the difference of slopes is at most $`r(m/2)-r(pm)\le r(2^{\ell-1}X)-r(2^{\ell+2}X')`$. Moreover the kernel difference is at most $`e^{-2^\ell}`$. The sum of the indices in a nonempty interval is $`O((2^\ell X)^2)`$, since then $`2^\ell X>1/2`$. Dividing by $`E_X`$ proves (4).

At the prescribed widths one has $`X'=p_j X_j/2\le X_{j+1}`$. For fixed $`\ell`$, the intervals $`[2^{\ell-1}X_j,2^{\ell+2}X_{j+1}]`$ have multiplicity at most five since $`X_{j+5}/X_{j+1}\ge16>8`$. Thus the sum over $`j`$ of the decreases in (4) is at most $`5r(1/2)`$, uniformly in $`\ell`$. The positive weights have finite sum. Summing (4) in either order gives the unconditional bound

~~~math
                 \sum_{j\ge0}\delta_j A(X_j)\ll r(1/2).
~~~

If $`h>0`$, each $`A(X_j)\ge h`$, so the relative errors are summable. Conversely (3) and $`A(X_j)\le C r(X_j)`$ give for all sufficiently late steps

~~~math
              1-\frac{r(X_{j+1})}{r(X_j)}\le C'\delta_j .
~~~

If $`\sum_j\delta_j<\infty`$, the ratios $`r(X_{j+1})/r(X_j)`$ have a strictly positive infinite product, by summability of their nonnegative differences from one. Multiplying them gives $`h=\lim_j r(X_j)>0`$. This proves (1).

## The rate of convergence to an Eisenstein series

The same Hecke translates also have a limit on the whole upper half-plane. Set $`B_p=T_pB/(p+1)`$ and, for functions of $`q=e^{2\pi iz}`$, use $`\|F\|_*=\sup_{x\in\mathbb R,\,y>0}y^2|F(e^{2\pi i(x+iy)})|`$. With absolute comparison constants, for every odd prime $`p`$,

~~~math
 0 < B_p(e^{-1})-hE(e^{-1})
 \ \asymp\ \|B_p-hE\|_*
 \ \asymp\ r(p)-h .
 \tag{5}
~~~

In particular $`B_p`$ converges to $`hE`$ in this norm and locally uniformly in the open disk. Convergence at rate $`O(1/p)`$ along even one unbounded sequence of primes, at the single point $`q=e^{-1}`$, is equivalent to attainment of $`h`$ by a nontorsion unit. This would imply $`h>0`$.

To prove (5), put $`k_m(q)=q^m/(1+q^m)`$. Equation (2) also holds with these kernels on the open disk by absolute convergence. Rearrangement gives

~~~math
 B_p-hE=\frac{B-hE}{p+1}
   +\frac{p}{p+1}\sum_{m\ge1}(g_{pm}/p-mh)k_m
   +\frac{p}{p+1}\sum_{m\ge1}(g_m-g_{pm}/p)k_{pm}.
~~~

All three terms are nonnegative at real $`0<q<1`$. At $`q=e^{-1}`$ the middle term at $`m=1`$ alone is at least $`(p/(p+1))k_1(e^{-1})(r(p)-h)`$. For the upper bound, the coefficient of $`k_m`$ in the middle sum is between zero and $`m(r(p/2)-h)\le 2m(r(p)-h)`$, by testing a minimizer at $`p`$ in the definition of $`r(p/2)`$. The coefficient of $`k_{pm}`$ is bounded by $`g_m\ll m`$. The elementary bound

~~~math
 t^2\sum_{m\ge1}\frac{m}{e^{mt}-1}
 \le\int_0^\infty\frac{u}{e^u-1}\,du \qquad(t>0)
~~~

follows by right-endpoint summation of a decreasing function. With $`t=2\pi y`$ it bounds the norm of the last sum by $`O(p^{-2})`$. It also bounds the norm of the first term by $`O(1/p)`$. Since $`r(p)-h\ge (\log2)/p`$, all errors are absorbed in (5). The value at $`q=e^{-1}`$ is bounded above by $`4\pi^2`$ times the norm. Local uniform convergence, including at zero, follows by bounding the norm on a fixed circle and using the maximum principle.

If a polynomial of degree $`d`$ attains $`h`$, testing it gives $`r(p)-h\le d\log2/p`$. Conversely, if $`p(r(p)-h)`$ stays bounded along a sequence, every corresponding minimizer of $`r(p)`$ has bounded degree and log measure tending to $`h`$. Its coefficients lie in a fixed finite box, so one of these polynomials attains $`h`$. Kronecker's theorem makes its measure strictly greater than one. The rate $`O(1/p)`$ for the actual scores remains open.

Finally, let $`\lambda=\log M(P_0)`$ for the degree-ten benchmark. If the benchmark persists, the distance from $`B_p`$ to $`\lambda E`$ is $`O(1/p)`$. After any first drop, the same distance tends to $`(\lambda-h)\|E\|_*>0`$ by (5) and the triangle inequality. Even convergence to the specified value $`\lambda E(e^{-1})`$ at the single point $`q=e^{-1}`$ along an unbounded sequence of odd primes would rule out a drop. [Equivalence with a first dyadic drop](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)
