# The first drop on prime grids after Möbius inversion

Fix $`0<\lambda<\log 2`$. Let $`G_m`$ be the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over the minimal polynomials of nontorsion algebraic units, where $`P^{[m]}`$ raises the roots to their $`m`$th powers with multiplicity. Put $`I=\{m\ge1:31\nmid m\}`$ and $`S=\{m\in I:\log G_m\ge\lambda m\}`$. If every such unit has log Mahler measure at least $`\lambda`$, then $`S=I`$. Otherwise $`S`$ is finite. Indeed $`2^dM(P)^m\le2^d\|P^{[m]}\|_1\le4^dM(P)^m`$ for $`d=\deg P`$, so a single unit below the threshold eventually excludes every width. [The score threshold and the first omission](the-logarithmic-slope-of-the-first-missing-eisenstein-term.md#how-small-can-a-nonzero-modular-defect-be)

For $`|q|<1`$ write $`L_S(q)=5/4+\sum_{m\in S}mq^m/(1-q^m)`$. Möbius inversion gives

~~~math
 V_S(q)=\sum_{r\ge1}\mu(r)\bigl(L_S(q^r)-5/4\bigr)
       =\sum_{m\in S}m q^m.
~~~

The expansions converge absolutely there, and $`\sum_{r\mid n}\mu(r)=\mathbf 1_{n=1}`$. Thus a finite $`S`$ gives a polynomial with integer coefficients. Full support gives the rational continuation

~~~math
 V_I(q)=\frac{q}{(1-q)^2}-31\frac{q^{31}}{(1-q^{31})^2}.
~~~

At $`q=-1`$ its value is $`15/2`$. Every finite support gives an integer, so its distance from $`15/2`$ is at least $`1/2`$, independently of the first omitted index. All boundary evaluations below use these polynomial or rational continuations.

The same boundary statements hold for the sharp first-drop selector $`c_m=(G_{64m^6}/1024)\bmod2`$, with $`S=\{m:c_m=1\}`$. The established score comparison gives precisely the alternatives used here. Persistence gives $`S=I`$, and any strict dyadic drop makes $`S`$ finite. In particular the Abel value at $`-1`$ is half-integral exactly in the persistence case. [Sharp selection and its finite transition](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

## Mean-square separation on a prime grid

Let $`p`$ be a prime with $`p\nmid 2\cdot3\cdot5\cdot31`$, and let $`\zeta=e^{2\pi i/p}`$. For every $`Q\in\mathbb Z[X]`$,

~~~math
 \frac1p\sum_{j=1}^{p-1}|V_I(\zeta^j)-Q(\zeta^j)|^2
 \ge \frac p{12}-\frac{\sqrt p}{6}-\frac1{6p}.
~~~

To prove it, first consider the samples of $`z/(1-z)^2`$ at $`z=\zeta^j`$, $`j\ne0`$. In the convention $`\widehat a(j)=\sum_{r=0}^{p-1}a_r\zeta^{jr}`$, their inverse transform, up to an additive constant in every coordinate, is $`r(p-r)/(2p)`$. Indeed its cyclic second difference $`a_{r-1}-2a_r+a_{r+1}`$ is $`\mathbf1_{r=0}-1/p`$. The Fourier multiplier of that difference is $`z+z^{-1}-2`$, whose reciprocal is $`z/(1-z)^2`$ for $`z\ne1`$.

The corresponding inverse transform for $`V_I`$ is therefore

~~~math
 a_r=\frac{r(p-r)-31s(p-s)}{2p},\qquad
 0\le s\lt p,\quad 31s\equiv r\pmod p.
~~~

Both products in the numerator are even. Consequently $`a_r\equiv cr^2/p\pmod1`$, where $`c`$ is any integer lifting $`(31^{-1}-1)/2`$ in $`\mathbb F_p`$. This is nonzero in $`\mathbb F_p`$ by the restriction on $`p`$. Group the coefficients of $`Q`$ by exponent modulo $`p`$ to obtain integers $`b_r`$. Parseval with the constant mode omitted gives the mean square in the theorem as $`\min_{u\in\mathbb R}\sum_r|a_r-b_r-u|^2`$. With $`\|x\|_{\mathbb R/\mathbb Z}`$ the distance to the nearest integer, its minimum over all integer polynomials is exactly

~~~math
 \min_{u\in\mathbb R}\sum_{r=0}^{p-1}\|cr^2/p-u\|_{\mathbb R/\mathbb Z}^2.
~~~

Indeed every integer vector $`b`$ occurs as the coefficient list of a polynomial of degree below $`p`$, and at fixed $`u`$ each coordinate may be rounded independently. The function $`\|x\|_{\mathbb R/\mathbb Z}^2`$ has Fourier constant $`1/12`$ and coefficients $`(-1)^h/(2\pi^2h^2)`$ for $`h\ne0`$, by integrating $`x^2`$ on $`[-1/2,1/2]`$. For $`p\nmid h`$, the mean of $`e^{2\pi i hcr^2/p}`$ over $`r`$ has magnitude $`p^{-1/2}`$. Squaring the sum and changing variables from $`(r,s)`$ to $`(r-s,r+s)`$ gives this directly. For $`p\mid h`$ the mean equals one. Since the sum of the absolute nonconstant Fourier coefficients is $`1/6`$, and those indexed by nonzero multiples of $`p`$ sum in absolute value to $`1/(6p^2)`$, the asserted lower bound follows uniformly in $`u`$. Averaging over $`u`$ gives the upper bound $`p/12`$ for the minimum over integer polynomials, so its leading constant is sharp in that class.

For the actual threshold series, full support gives zero discrepancy on every grid. A finite support has the displayed lower bound on every grid and the half-integer separation at $`-1`$. To establish a positive measure gap by this test, one still needs an independent upper estimate below one of those margins for the actual scores at some $`\lambda>0`$. Agreement of any finite initial segment controls values inside the unit disk and by itself gives no such boundary estimate.
