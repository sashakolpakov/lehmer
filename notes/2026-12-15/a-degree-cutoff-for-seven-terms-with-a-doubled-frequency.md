# A degree cutoff for seven terms with a doubled frequency

Let $`u,v`$ be coprime positive integers with $`u\notin\{v,2v\}`$. Put $`h=\max(u,2v)`$ and let $`A,a,b,c`$ be arbitrary nonzero integers. The polynomial

~~~math
 P(T)=T^h\{A(T^u+T^{-u})+a(T^v+T^{-v})+b(T^{2v}+T^{-2v})+c\}
~~~

has degree $`d=2h`$. **If $`M(P)\le4/3`$, then $`d\le2^{87}`$.** This covers every primitive triple of centered frequencies containing a doubled pair, in any order. For monic irreducible inputs it bounds the degree of every exception to $`\Delta_{d^2}/\Delta_{d^2-1}>(4/3)^2`$ in this class. Indeed that ratio is at least $`M(P)^2`$, and below the cutoff the coefficient bounds $`\lvert [T^j]P\rvert\le (4/3)\binom dj`$ give finite lists. For a polynomial with a common frequency divisor, the statement applies to the degree after removing the power substitution. [Gram inequality](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [Earlier reduction to finitely many frequency planes](../2026-12-14/which-sparse-reciprocal-polynomials-can-pass-the-six-fifths-cutoff.md)

In fact the minimum measure among the displayed polynomials of degree $`2h`$ tends, as $`h\to\infty`$, to $`e^{I_*}`$, where

~~~math
 I_* = \frac1\pi\int_0^\pi
   \mathop{\mathrm{arcosh}}\!\left(\max\left(1,
      \frac{|4\cos^2 t+2\cos t-1|}{2}\right)\right)\,dt .
~~~

The limits below apply to the measure of the whole polynomial and also to the measure of an irreducible factor when its cofactor is cyclotomic.

## How many moments the degree preserves

Write $`m=\log M`$. Introduce two independent circle variables and put

~~~math
 F(X,Y)=A(Y+Y^{-1})+a(X+X^{-1})+b(X^2+X^{-2})+c.
~~~

Let $`L=2(|A|+|a|+|b|)+|c|`$. In each of the two settings use the random variable $`Z=|P|^2/L^2`$ or $`Z=|F|^2/L^2`$ with Haar probability measure. If $`d>8N`$, their moments agree through order $`N`$. Indeed every Fourier monomial $`X^iY^j`$ in $`|F|^{2s}`$, $`s\le N`$, satisfies $`|i|\le4N`$ and $`|j|\le2N`$. Under $`X=T^v,Y=T^u`$ an extra constant term would require $`(i,j)`$ to be a nonzero multiple of $`(u,-v)`$. At least one of $`u>4N`$ or $`v>2N`$ holds.

For completeness set $`B=N+1`$, $`\beta=1/12`$, and let $`T_B`$ denote the Chebyshev polynomial. Define

~~~math
 U(t)=\frac{1-T_B(1-2t)}{2B^2t},\qquad
 J_N=\log L-\frac12\,\mathbb E\int_Z^1\frac{1-U(t)}{t}\,dt .
~~~

Here $`U(0)=1`$ and $`0\le U(t)\le\min(1,(B^2t)^{-1})`$ on $`[0,1]`$, by the sine formula. Thus $`J_N`$ depends only on moments through order $`N`$ and bounds the log measure from above. In one variable Theorem 4.6 with its parameter tending to zero gives the sublevel bound $`42(r/\max_j |[T^j]P|)^{1/6}`$ at radius $`r`$. Since $`L\le7\max_j|[T^j]P|`$, this gives $`\Pr(Z\le t)\le84t^\beta`$. Integrating this bound first up to $`B^{-2}`$, then from $`B^{-2}`$ to one, gives

~~~math
 0\le J_N(P)-m(P)
  =\frac12\int_0^1\Pr(Z\le t)\,U(t)\,\frac{dt}{t}
  \le\frac{42}{\beta(1-\beta)}B^{-2\beta}
  <550(N+1)^{-1/6}.
~~~

Consequently $`m(P)\ge m(F)-550(N+1)^{-1/6}`$ whenever $`d>8N`$. This error is uniform in the four coefficients. [Small-value estimate, Theorem 4.6](https://arxiv.org/pdf/2203.12259) · [Derivation for normalized moments](a-finite-degree-model-for-polynomials-with-a-prescribed-number-of-terms.md)

## The smallest torus integral

Jensen's formula in $`Y`$ gives $`m(F)\ge\log |A|`$, and in $`X`$ gives $`m(F)\ge\log |b|`$. Thus if either magnitude exceeds one, $`m(F)\ge\log 2`$. For the remaining torus integrals, first multiply $`F`$ by a sign to make $`c>0`$. Translate $`Y\mapsto-Y`$ if needed to make $`A=1`$ and $`X\mapsto-X`$ if needed to make $`a>0`$. These operations preserve Haar measure and leave $`b\in\{-1,1\}`$.

Write $`G(x)=4bx^2+2ax+c-2b`$ and $`J(s)=\mathop{\mathrm{arcosh}}(\max(1,|s|/2))`$. The quadratic in $`Y`$ has reciprocal roots, so Jensen gives

~~~math
                  m(F)=\pi^{-1}\int_0^\pi J(G(\cos t))\,dt .
~~~

If $`c\ge5`$, then $`G(\cos t)\ge3`$ for $`0\le t\le\pi/2`$, giving $`m(F)\ge\mathop{\mathrm{arcosh}}(3/2)/2>41/100`$. If $`a\ge5`$, then $`G(\cos t)\ge4`$ for $`0\le t\le\pi/3`$, giving $`m(F)\ge\mathop{\mathrm{arcosh}}(2)/3>41/100`$.

For $`1\le a,c\le4`$ and $`b=\pm1`$, the rational calculation below gives $`m(F)>13/40`$ at $`(a,b,c)=(1,1,1)`$ and $`m(F)>419/1000`$ at every other triple. At $`(1,1,1)`$ the integral is $`I_*`$. Also $`I_*\le97/240<41/100`$. To see the upper bound, partition $`[0,3\pi/10]`$ at $`\pi/6,\pi/4`$. The integrand is at most $`8/5,5/4,2/3`$ on these three intervals respectively, by the endpoint cosine values and the increasing function $`4x^2+2x-1`$ for $`x\ge0`$. It vanishes beyond $`3\pi/10`$ since $`-1\le\cos t\le\cos(3\pi/10)<3/5`$ there. The three upper rectangles sum to $`97/240`$.

It follows that $`m(F)\ge I_*>13/40`$ for every coefficient choice. With $`N=2^{84}`$ the error is less than $`550/2^{14}<7/200`$, giving $`m(P)>29/100>\log(4/3)`$ for $`d>2^{87}`$. The last comparison follows by keeping the first four terms of the exponential series at $`29/100`$.

To see that $`I_*`$ is the limiting minimum, first let $`N\to\infty`$ in the uniform lower estimate with $`8N<d`$. For the upper bound use $`v=1,u=h\ge3,A=a=b=c=1`$ at every half-degree $`h`$. The measures parametrized by $`(T,T^h)`$ converge weakly to two-torus Haar measure because the average of each fixed nonconstant character eventually vanishes. Bounding $`\log|F|`$ above by the continuous function $`\log\max(\varepsilon,|F|)`$, then letting $`\varepsilon\downarrow0`$, gives $`\limsup m(P)\le I_*`$. The minimum at each degree exists since any fixed upper bound on measure bounds all the coefficients.

## Rational quadrature certificate

Fold the two half-intervals onto $`0\le s=\tan(t/2)\le1`$, using both signs of $`x=(1-s^2)/(1+s^2)`$. On each cell use a lower bound on $`2/(\pi(1+s^2))`$ from $`\pi<22/7`$. Both endpoint squares bound $`x^2`$ on that cell since $`x`$ has fixed sign. If an interval enclosure of $`G(x)`$ gives $`|G(x)|\ge H\ge2`$, the identity $`\mathop{\mathrm{arcosh}}(H/2)=2\mathop{\mathrm{artanh}}\sqrt{(H-2)/(H+2)}`$ gives a lower bound by rounding the square root down and retaining the first three terms of its positive series. When the interval does not certify $`|G(x)|>2`$, the code takes zero. All comparisons are rational.

~~~python
from fractions import Fraction as Q
from itertools import product
from math import isqrt

cells = []
parts, scale = 64, 2048
for i in range(parts):
    left, right = Q(i, parts), Q(i + 1, parts)
    xlo = (1 - right**2) / (1 + right**2)
    xhi = (1 - left**2) / (1 + left**2)
    weight = Q(7, 11 * parts) / (1 + right**2)
    cells.extend([(xlo, xhi, weight), (-xhi, -xlo, weight)])

def lower_integral(a, b, c):
    total = Q(0)
    for xlo, xhi, weight in cells:
        low, high = sorted((4*b*xlo**2, 4*b*xhi**2))
        low += 2*a*xlo + c - 2*b
        high += 2*a*xhi + c - 2*b
        height = max(low, -high, Q(2))
        ratio = (height - 2) / (height + 2)
        y = Q(isqrt(scale**2 * ratio.numerator // ratio.denominator), scale)
        total += 2*weight*(y + y**3/3 + y**5/5)
    return total

others = []
for a, b, c in product(range(1, 5), (-1, 1), range(1, 5)):
    bound = lower_integral(a, b, c)
    if (a, b, c) == (1, 1, 1):
        assert bound > Q(13, 40)
        assert int(10000 * bound) == 3253
    else:
        others.append(bound)
assert len(others) == 31 and int(10000 * min(others)) == 4199
~~~
