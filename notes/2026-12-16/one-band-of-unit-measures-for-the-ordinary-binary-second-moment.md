# One band of unit measures for the ordinary binary second moment

Fix real numbers $`0<b<c<(\log 2)/2`$, with natural logarithms. For a prime $`p`$ let $`n=\lceil\log_2p\rceil`$ and $`Y_p(x)`$ be the number of sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Use the nonzero multipliers of order at least $`(\log_2p)\log_2\log_2\log_2p`$. Among them let $`S_p(b,c)`$ consist of the roots modulo $`p`$ of at least one monic irreducible nontorsion unit polynomial $`P`$ of degree below $`n`$ with $`b<\log M(P)\le c`$. Count a residue just once. Define

~~~math
 U_{b,c}(X)=\frac{1}{\pi(2X)-\pi(X)}
       \sum_{X\lt p\le2X}\sum_{x\in S_p(b,c)}Y_p(x)^{-2},
 \qquad D(b,c)=\liminf_{X\to\infty}\frac{-\log U_{b,c}(X)}{\log X}.
~~~

Use $`-\log0=+\infty`$. If $`D(b,c)>2b/\log2`$ for even one such band, then **every nontorsion algebraic unit** $`\alpha`$ satisfies

~~~math
       \log M(\alpha)\ge
       \min\left\{c-b,\ \frac{D(b,c)\log2}{2}-b\right\}>0.              \tag{1}
~~~

Conversely any positive uniform gap gives bands below the gap with $`D(b,c)=+\infty`$. The same conclusions hold if $`Y_p(x)^{-2}`$ is replaced by the square of the collision probability of two independent fair binary words. In either case the unconditional estimate for small $`b`$ already gives

~~~math
              D(b,c)\ge \frac{2}{\log2}
                \left(b-O\!\left(b e^{-\pi^2/(2\mathrm e b)}\right)\right).       \tag{2}
~~~

The constant in the error is absolute. A strict improvement above $`2b/\log2`$ for one fixed band is open.

## The exact rate on a band

For a unit polynomial $`P`$ in this band let $`h(P)=\inf_m m^{-1}\log Y_m(P)`$, counting native binary sums at any complex root. Submultiplicativity makes this a limit. If the band contains a polynomial, then

~~~math
                 D(b,c)=\frac{2}{\log2}
                              \inf_{P:\ b<\log M(P)\le c}h(P).
~~~

For the collision version use the limit of minus the log native collision probability per bit, again the infimum by concatenation. Native box counting gives $`h(P)\le\log M(P)`$ for both rates. For each fixed $`P`$, a positive proportion of the dyadic primes eventually supply an eligible degree-one reduction. Reduction can only merge native sums, hence the prime mean has exponent at most $`2h(P)/\log2`$. Conversely the bounded-measure list at either width in the dyad has $`X^{o(1)}`$ entries. For support, take one word representative per native endpoint at each listed polynomial. The summed excess of reciprocal modular support over reciprocal native support at its reduced roots costs $`X^{-1+o(1)}`$ in the prime mean, by the nonzero-resultant bound for two distinct representatives. The same estimate for the collision excess uses two independent fair words instead. Squaring changes the error by at most a factor of two. The exponent for the native list is at least $`2\inf h(P)/\log2`$, and $`2\inf h(P)/\log2\le2c/\log2<1`$ absorbs the error. These estimates prove the displayed identity, with an actual limit. [Prime reductions, native packing and representative comparison](the-prime-moments-of-collisions-of-ordinary-binary-words.md#the-moment-law-for-the-number-of-distinct-sums)

## Sending any small measure into the band

Write $`H=\log M(\alpha)>0`$. Partition the conjugates of $`\alpha`$ by root-of-unity quotient. Galois transitivity makes the classes equally large, say of size $`e`$. The product of all the members of one class is a unit $`\beta`$. Each class product is its representative to the power $`e`$ times a root of unity. Thus the products of two distinct classes have nontorsion quotient. These distinct products form one Galois orbit, and the modulus of a class product is the product of the moduli in that class. In particular $`\log M(\beta)=H`$. For every integer $`k\ge1`$ the powered class products still form a single orbit of the same size. Consequently the minimal polynomial of $`\beta^k`$ has $`\log M(\beta^k)=kH`$, with no extra multiplicity. [Class products and distinct powered conjugates](when-a-slow-ordinary-word-supplies-a-short-polynomial-at-both-prescribed-strides.md#recovering-a-relation-at-another-multiplier-of-the-same-prime)

If $`H<c-b`$, take $`k=\lfloor b/H\rfloor+1`$. Then $`b<kH\le b+H<c`$. Its minimal polynomial belongs to the band, so the rate just proved gives $`D(b,c)\le2kH/\log2\le2(b+H)/\log2`$. Together with the alternative $`H\ge c-b`$, this proves (1).

## A theta bound and a cutoff of ten sevenths

Put $`\vartheta(a)=\sum_{j\in\mathbb Z}e^{-aj^2}`$. For every integer $`r\ge1`$ the two-word Gaussian comparison on $`r`$ progressions gives both native rates the lower bound

~~~math
       h(P)\ge \frac1r\log
       \frac{\vartheta(1/r)}{\vartheta(\exp(2r\log M(P))/r)}
       \ge \frac1r\log\frac{\vartheta(1/r)}{\vartheta(e^{2rb}/r)} .
~~~

The support bound follows from Cauchy–Schwarz. This is the degree-free term of the finite-width inequality and holds even when a power lowers the degree. Choose $`r`$ nearest to $`1/(2b)`$ for small $`b`$. By Poisson summation the last lower bound is at least $`b-r^{-1}\log\vartheta(\pi^2r e^{-2rb})`$. Here $`r e^{-2rb}=1/(2\mathrm e b)+O(b)`$ by stationarity of $`u e^{-2u}`$ at $`u=1/2`$. The exponential tail of the theta sum yields (2). [Finite-width Gaussian inequality (3) and progression ranks](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

For the unrestricted second moment one can also lower the previous golden-ratio cutoff to $`10/7`$. Keep every eligible residue except roots of nontorsion unit polynomials of degree below $`n`$ and measure at most $`10/7`$. The remaining inverse-square prime mean, and the analogous collision mean, both equal $`X^{-1+o(1)}`$. Indeed take $`r=2`$ and $`b=\log(10/7)`$ in the theta bound. Then $`e^{4b}/2=5000/2401>\log8`$, so the denominator is at most $`1+1/4+2\cdot8^{-4}/(1-8^{-5})<1.251`$. The numerator is at least $`\sqrt{2\pi}>2.505`$ by Poisson summation. The lower bound on every surviving native rate is strictly above $`(\log2)/2`$. Apply the restricted second-moment law. The mean of the corresponding normalized cusp coefficient is therefore at most $`X^{-1+o(1)}`$. [Restricted moment law](the-prime-moments-of-collisions-of-ordinary-binary-words.md#the-full-inverse-square-estimate-away-from-small-measure-roots) · [Cusp coefficient and error](the-prime-moments-of-collisions-of-ordinary-binary-words.md#one-cusp-coefficient-involving-only-the-original-bits)
