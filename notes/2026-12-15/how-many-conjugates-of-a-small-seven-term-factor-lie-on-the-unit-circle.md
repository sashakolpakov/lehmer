# How many conjugates of a small seven-term factor lie on the unit circle?

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$. A signed polynomial has coefficients in $`\{-1,0,1\}`$. Its terms are counted after collecting equal powers. The span of a Laurent polynomial is its greatest occupied exponent minus its least.

Fix $`C>0`$. Suppose $`W(x)=0`$ for some nonzero signed Laurent polynomial $`W`$ with at most seven terms and span at most $`Cn`$. Either of the following additional observations suffices for a **uniform positive bound $`Y_n(x)\ge\exp(cn)`$** at all sufficiently large primes.

* For some fixed integer $`J\ge0`$, $`W`$ has at most $`J`$ distinct complex zeros on the unit circle that are not roots of unity. Here $`c`$ depends only on $`C,J`$.
* For some fixed integer $`B\ge1`$, there is a nontrivial modular identity

  ~~~math
             \sum_j b_j x^{e_j}=\left(\sum_j b_j\right)x^a,
             \qquad b_j\in\mathbb Z_{>0},\quad \sum_j b_j\le B .
  ~~~

  All the indices $`a,e_j`$ lie in an interval of span at most $`Cn`$, and at least one $`e_j\ne a`$. Here $`c`$ depends only on $`C,B`$. The intervals for the two observations may start at different indices.

The first test uses only the given signed relation. Its zero count can be checked by removing the initial monomial and the cyclotomic factors and counting the unit-circle zeros of the squarefree part. The second uses only field equalities and the coefficients and exponents of their witnesses.

## An angular bound for an irreducible factor

Consider any sequence of noncyclotomic irreducible factors $`P`$ of signed polynomials with exactly seven terms. Ignore monomial factors and take $`P`$ primitive. If $`H=\log M(P)\to0`$, then, with $`d=\deg P`$,

~~~math
 \liminf\frac{\#\{z:P(z)=0,\ |z|=1\}}{d}
 \ \ge\ \gamma
 :=1-\frac2\pi\left(\arcsin\frac34-\arcsin\frac14\right)
 =0.620968\ldots .                                                       \tag{1}
~~~

In particular (1) gives $`\gamma>1/2>11/35`$, since $`\sin(\arcsin(1/4)+\pi/4)=(1+\sqrt{15})/(4\sqrt2)>3/4`$. Every zero counted in (1) has infinite multiplicative order by the irreducibility and noncyclotomicity of $`P`$.

After removing a monomial and fixing overall sign, the seven-term structure theorem gives, eventually along the sequence,

~~~math
 W(T)=A(T)+\sigma T^s+T^{2s}A(T^{-1}),\qquad
 A(T)=1+bT^a+eT^D,\qquad
 0<a<D<s,\quad b,e,\sigma\in\{1,-1\}.                                  \tag{2}
~~~

The end-triple bound in that proof gives $`D=o(d)`$. Dobrowolski's bounded-term factor inequality gives $`M(P)-1\ge0.31d/(7!\,2s)`$, so $`s/d\to\infty`$ and $`s/D\to\infty`$. The signed endpoints make a root $`\alpha`$ of $`P`$ an algebraic unit, with absolute logarithmic height $`h(\alpha)=H/d`$. These conclusions also apply when the occupied exponents have a common divisor. [Seven-term structure and end widths](../2026-12-14/a-small-factor-of-a-seven-term-signed-word-forces-exact-reciprocity.md) · [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

Write a conjugate as $`z=\exp(t+i\theta)`$, where $`t=\log|z|`$. Averaging over all $`d`$ conjugates gives $`\mathbb E D|t|=2Dh(\alpha)=o(1)`$ by the product formula. The algebraic numbers $`\alpha^a`$ are nontorsion and $`h(\alpha^a)\le Dh(\alpha)\to0`$. Northcott's theorem implies that every fixed degree bound eventually fails, so their conjugates equidistribute around the unit circle by Bilu's theorem. Every conjugate of $`\alpha^a`$ occurs with the same multiplicity among the $`z^a`$. Consequently $`e^{ia\theta}`$ tends to uniform angular distribution. Multiplication by $`b=\pm1`$ preserves this limiting distribution, even if the sign varies. This uses only one angular coordinate and allows all integer relations between $`a`$ and $`D`$. [Bilu, *Limit distribution of small points on algebraic tori*](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Fix $`0<\eta<1/4`$. Whenever $`|1+b e^{ia\theta}|`$ is below $`1/2-\eta`$ or above $`3/2+\eta`$, the reverse triangle inequality gives

~~~math
                   |A(e^{i\theta})|>1/2+\eta .                          \tag{3}
~~~

The discarded angular band has endpoints of Haar measure zero. For a uniform angle $`u`$, the distribution function of $`|1+e^{iu}|`$ at $`0\le v\le2`$ is $`(2/\pi)\arcsin(v/2)`$. Thus the limiting fraction of conjugates satisfying the sufficient angular condition for (3) tends to $`\gamma`$ as $`\eta\downarrow0`$.

## Why these angles give exact unit modulus

For an angle obeying (3), define $`A_+(u)=A(e^{u+i\theta})`$ and $`A_-(u)=A(e^{-u-i\theta})`$ for real $`u`$ between $`0`$ and $`t`$. Consider

~~~math
                A_-(u) Z^2+\sigma Z+A_+(u)=0.                          \tag{4}
~~~

At $`u=0`$ the exterior coefficients are conjugate. Writing $`A_+(0)=r e^{i\phi}`$ and $`Z=e^{i\phi}V`$ gives $`rV^2+\sigma V+r=0`$, whose two distinct roots have modulus one because $`r>1/2+\eta`$. The absolute value of the discriminant of (4) at zero is at least $`4(1/2+\eta)^2-1`$.

There is a $`\delta_\eta>0`$ independent of $`a,D`$ and the angle such that for $`D|u|\le\delta_\eta`$ the discriminant stays bounded away from zero and both exterior coefficients have moduli bounded above and away from zero. Indeed each differs from its initial value by at most $`2(e^{D|u|}-1)`$, and initially their moduli lie between $`1/2+\eta`$ and $`3`$. The quadratic formula and the product of the roots give upper and positive lower bounds on both root moduli there. Along either continuous root branch, implicit differentiation yields

~~~math
        \frac{Z'}Z=-\frac{A_-' Z+A_+'/Z}{2A_- Z+\sigma},
                 \qquad |Z'/Z|\le C_\eta D.                             \tag{5}
~~~

The denominator has modulus equal to the square root of the discriminant modulus. The two coefficient derivatives are bounded by $`2D e^{D|u|}`$, which proves the uniform estimate. If $`D|t|\le\delta_\eta`$, continue the branch ending at $`Z(t)=z^s`$, a root of (4) by (2). Since $`|Z(0)|=1`$, integration of (5) gives

~~~math
                        s|t|\le C_\eta D|t| .
~~~

Eventually $`s>C_\eta D`$, forcing $`t=0`$. By the estimate on $`\mathbb E D|t|`$, the fraction with $`D|t|>\delta_\eta`$ tends to zero. Taking the lower limit and then sending $`\eta`$ to zero proves (1).

## Transferring the two tests

Suppose a sequence satisfying either test has $`(\log Y_n(x))/n\to0`$. The all-prime inverse gives a monic irreducible noncyclotomic unit polynomial $`P`$ marked by $`P(x)=0`$ modulo $`p`$, with $`H=o(1)`$ and $`d=o(n)`$. Its degrees tend to infinity by Northcott's theorem. Every modular relation in this proof lifts to $`P`$. Indeed after removing a monomial, any of its test polynomials $`F`$ has degree at most $`Cn`$ and coefficient one-norm bounded by $`\max(7,2B)`$, using $`7`$ alone in the first test. If $`P`$ did not divide $`F`$, then its nonzero resultant with $`F`$ would be divisible by $`p`$ and would obey

~~~math
          \log|\operatorname{Res}(P,F)|
          \le d\log\|F\|_1+CnH=o(n)<\log p .
~~~

This proves the lifting assertion. [All-prime inverse at the original width](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Pass to a subsequence with a fixed number of occupied sites of $`W`$. Hosts of at most five signed terms already have a uniform factor gap. If there are six, a vanishing-measure sequence must eventually be a separated reflected pair of trinomials with separation-to-seed-width ratio tending to infinity. The six-term factor theorem then puts a fraction $`1-o(1)`$ of the roots of $`P`$ exactly on the circle. For seven sites use (1). Thus in either remaining case the number of nontorsion unit-circle zeros of $`P`$ tends to infinity. They are distinct and are all zeros of $`W`$, contradicting the first test. [Factor gap for at most five terms](../../research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md) · [Six-term reduction](../../research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md) · [Fraction on the circle for six terms](../../research/lehmer-mahler-measure/the-mahler-mass-of-each-factor-in-reciprocal-trinomial-pairs.md)

For the second test take any one of those unit-circle roots $`z`$. The lifted average gives $`\sum_j b_j z^{e_j-a}=\sum_j b_j`$. Taking real parts shows that every summand has $`\operatorname{Re}z^{e_j-a}=1`$, hence $`z^{e_j-a}=1`$. At least one exponent difference is nonzero, contradicting nontorsion. Both contradictions prove the asserted uniform positive bounds. The constants obtained by this argument are qualitative. A lone seven-term host with an unbounded number of nontorsion circle zeros is outside the first test.

## A positive sum one below the triangle bound

Keep the signed relation $`W(x)=0`$ and the span and order hypotheses above. Fix $`B\ge3`$ and a nonzero integer $`\ell`$. Suppose that for some $`3\le b\le B`$ the same multiplier satisfies

~~~math
                         \sum_{j=1}^b x^{u_j}=(b-1)x^v ,
~~~

where all displayed indices lie in an interval of span at most $`Cn`$, and the left multiset contains $`t,t+\ell,t+2\ell`$. Then $`Y_n(x)\ge\exp(c_{B,C,\ell}n)`$ at every sufficiently large prime. Indeed the same resultant bound lifts this identity, of coefficient one-norm at most $`2B-1`$. At any unit-circle conjugate $`z`$, the remaining $`b-3`$ summands have total modulus at most $`b-3`$. Consequently $`|1+z^\ell+z^{2\ell}|\ge (b-1)-(b-3)=2`$. Its modulus is $`|1+2\operatorname{Re}(z^\ell)|`$, so $`\operatorname{Re}(z^\ell)\ge1/2`$.

On a sequence with vanishing growth rate, $`\alpha^\ell`$ is nontorsion of height $`|\ell|H/d\to0`$. Bilu's theorem places only a fraction $`1/3+o(1)`$ of the angular projections of the conjugates $`z^\ell`$ in the closed arc $`|\arg z^\ell|\le\pi/3`$, including the constant multiplicity of these conjugates. Every unit-circle conjugate would have to lie over this arc, whereas their limiting lower fraction is at least $`\gamma>1/2`$ in the seven-term case and is one in the six-term case. The smaller hosts already have a uniform factor gap. This proves the additional test.
