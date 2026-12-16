# Subset sums at fractional powers in a prime cycle

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and let $`Y_p(x)`$ count the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Fix $`t\ge1`$ and $`\kappa,\sigma\ge0`$ with $`3(\kappa+\sigma)<1`$. At a density-one set of primes the following implication holds uniformly for $`x`$ of multiplicative order at least $`n`$. Take any $`y\ne0`$ with

~~~math
                 y^q=x^a,\qquad 1\le q,|a|\le p^\kappa.
~~~

For every subset $`J`$ of the integers from $`\lfloor t/2\rfloor+1`$ through $`t`$ put $`z_J=1+\sum_{j\in J}y^j`$. If any $`z_J`$ is zero, or if two distinct subsets give nonzero values satisfying

~~~math
         (z_J/z_K)^b=x^u,\qquad 1\le b\le p^\sigma,\quad |u|\le p^\sigma,
~~~

then $`Y_p(x)>p^{\delta_t}`$ for an absolute-in-$`p`$ constant $`\delta_t>0`$ and all sufficiently large retained primes. Both exponent bounds may include prescribed factors $`p^{o(1)}`$. In particular, with $`t=1`$ a single relation $`(1+y)^b=x^u`$ suffices. The exponents defining $`y`$ and the exponents on its subset sum can all grow as $`p^\theta`$ for any fixed $`\theta<1/6`$.

With subpower input exponents $`q,|a|`$, this yields a subgroup test. At sufficiently slow eligible $`x`$, each pair $`z_J,z_K`$ for $`J\ne K`$ generates, through the two residues $`x,z_J/z_K`$, a group of order exceeding $`p^{2/3-\epsilon}`$ for every fixed $`0<\epsilon<2/3`$ at density-one primes. In the general input range the exponent is $`2/3-2\kappa-\epsilon`$ when positive. This lower bound applies to all $`2^{\lceil t/2\rceil}`$ subset sums simultaneously. The presence of an obstructing pair at every sufficiently slow multiplier is open.

## Lifting the two power equations

Write $`g=n^{-1}\log Y_p(x)`$ and $`H(\alpha)=\log M(\alpha)=\deg(\alpha)h(\alpha)`$, where $`h`$ is absolute logarithmic height. Along any eligible sequence with $`g\to0`$, the all-prime inverse theorem supplies a monic irreducible nontorsion unit polynomial $`P`$, of degree $`d\le n`$, with $`P(x)=0`$ modulo $`p`$ and $`H(\alpha)\le(1+o(1))g`$ for its roots. It is reciprocal by the nonreciprocal measure gap. The catalogue of all such polynomials with $`H\le1`$ on $`X<p<2X`$ has size $`X^{o(1)}`$. These facts are also the inputs to the earlier test for one sparse zero of a fractional power. [Quantitative inverse theorem](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Catalogue and fractional-power test](one-sparse-collision-at-a-fractional-power-forces-ordinary-binary-growth.md)

For ordinary binary polynomials $`F,G`$ of degree at most $`t`$ and signed integers $`a,u`$, consider the algebraic integer

~~~math
 R(\alpha)=\prod_{\beta^q=\alpha^a}
                  \big(F(\beta)^b-\alpha^uG(\beta)^b\big).
~~~

This product lies in $`\mathbb Q(\alpha)`$ by Galois invariance. The powers of $`\alpha`$ are units and the $`\beta`$ are algebraic integers. A modular solution makes $`R(\alpha)`$ vanish at any place carrying $`\alpha`$ to $`x`$, by the defining resultant. If its rational norm is nonzero, its log absolute value is at most

~~~math
 qd\big(\log2+b\log(t+1)\big)
                 +\big(bt|a|+q|u|\big)H(\alpha).
~~~

Indeed at each embedding the two polynomial values are bounded by $`(t+1)\max(1,|\beta|)^t`$. The sum of $`\log^+|\alpha^a|`$ over embeddings equals $`|a|H(\alpha)`$ for either sign of $`a`$. For a single zero use $`\prod_{\beta^q=\alpha^a}F(\beta)`$, with the same upper bound. The single-zero tests only use nonzero $`F`$.

With $`Q=X^{\kappa+o(1)}`$ and $`B=X^{\sigma+o(1)}`$, there are $`O(Q^2B^2)`$ exponent choices, and each nonzero norm has log magnitude $`O(QB[n\log(2t+2)+t])`$. Sum over the catalogue and all $`O(4^{t+1})`$ pairs of polynomials. At fixed $`t`$, or even uniformly for all $`t\le T(p)`$ with prescribed $`T(p)=o(\log p)`$, the total is $`X^{3(\kappa+\sigma)+o(1)}`$. Removing the prime divisors of these nonzero norms costs $`o(X/\log X)`$ primes per dyad. At every remaining prime, a modular witness implies a native zero $`R(\alpha)=0`$.

## A degree bound independent of all four exponents

Choose $`\beta`$ in the product giving zero. For a single-zero test or a common zero of $`F`$ and $`G`$, it satisfies a nonzero polynomial of degree at most $`t`$. Otherwise $`F(\beta)/G(\beta)`$ is nonzero and its $`b`$th power is $`\alpha^u`$. Extend the conjugacy taking $`\alpha`$ to $`\alpha^{-1}`$ to an automorphism $`\tau`$ of the algebraic closure. Since $`\beta^q=\alpha^a`$, write $`\tau\beta=\eta/\beta`$ with $`\eta^q=1`$. Multiplying the two conjugate equations gives

~~~math
             F(\beta)F(\eta/\beta)=\omega G(\beta)G(\eta/\beta),
                         \qquad \omega^b=1.
~~~

For $`F_J(Z)=1+\sum_{j\in J}Z^j`$, every coefficient of $`Z^j`$ with $`j>t/2`$ in $`F_J(Z)F_J(\eta/Z)`$ equals $`\mathbf1_{j\in J}`$. No two positive input indices differ by more than $`t/2`$. Hence for $`J\ne K`$ the Laurent difference in the last equation is nonzero for **all** $`\eta,\omega`$. Clearing $`Z^{-t}`$ gives degree at most $`2t`$. The same conclusion holds for any two nonempty ordinary words of degree at most $`t`$ whose occupied exponent sets have different diameters, since their highest lags then differ.

Write $`L=\mathbb Q(\eta,\omega)`$ in this case and $`L=\mathbb Q`$ in the single-zero case. Then $`[L(\beta):L]\le2t`$. Set $`E=\mathbb Q(\alpha^a)`$ and $`\lambda=N_{\mathbb Q(\alpha)/E}\alpha`$. The identity $`\lambda^a=(\alpha^a)^{[\mathbb Q(\alpha):E]}`$ shows that $`\lambda`$ is nontorsion. The height inequality for a product gives $`h(\lambda)\le[\mathbb Q(\alpha):E]h(\alpha)`$ and hence $`H(\lambda)\le H(\alpha)`$. Since $`\lambda\in E\subseteq\mathbb Q(\beta)`$, its relative degree $`D=[L(\lambda):L]`$ is at most $`2t`$, independently of $`q,b,a,u`$. Amoroso and Zannier's Theorem 1.1 gives an absolute $`c>0`$ such that

~~~math
 h(\lambda)\ \ge\ \frac{c}{D}
             \left(\frac{\log\log(5D)}{\log(2D)}\right)^{13} .
~~~

For fixed $`t`$ this contradicts $`H(\alpha)\to0`$. Choosing a fixed positive rate threshold small enough in the inverse theorem proves the uniform assertion. [Amoroso and Zannier, *A relative Dobrowolski lower bound over abelian extensions*, Theorem 1.1](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=3)

For the subgroup claim choose $`\sigma<1/3-\kappa`$ with $`2\sigma>2/3-2\kappa-\epsilon`$. At the same density-one primes one can ensure $`\mathop{\mathrm{ord}}_p(x)>p^\sigma`$ whenever $`g`$ is sufficiently small. Indeed the nonzero norms of $`\alpha^v-1`$ with $`1\le v\le (2X)^\sigma`$ cost in total $`X^{2\sigma+o(1)}`$ in the same catalogue, by the bound $`d\log2+vH(\alpha)`$. If the joint group had order at most $`p^{2/3-2\kappa-\epsilon}`$, two of the $`(\lfloor p^\sigma\rfloor+1)^2`$ products $`x^i(z_J/z_K)^j`$ with $`0\le i,j\le p^\sigma`$ would agree. The order bound forces their $`j`$'s to differ, giving precisely the forbidden relation after interchanging the products if needed.

There is also a quantitative gain for growing $`t\to\infty`$, $`t\le T(p)`$. Along any sequence with a witness,

~~~math
      g\ \ge\ \left(\frac94-o(1)\right)
                      \left(\frac{\log\log t}{\log t}\right)^3.
~~~

It suffices to consider $`g\to0`$. Since $`H(\lambda)\le1`$, the relative estimate first bounds its **absolute** degree by $`O(t\log^{13}(3t))`$. This degree tends to infinity by finiteness of bounded-degree, bounded-measure polynomials. Louboutin's ordinary degree bound now gives the displayed exponent three and leading constant through $`g\ge(1-o(1))H(\alpha)\ge(1-o(1))H(\lambda)`$. Only the short block length enters the logarithm, even when its stride and the power exponents grow polynomially with $`p`$. [Louboutin's degree bound and the same conversion to a growth exponent](one-sparse-collision-at-a-fractional-power-forces-ordinary-binary-growth.md#the-growth-exponent-and-the-remaining-cases)
