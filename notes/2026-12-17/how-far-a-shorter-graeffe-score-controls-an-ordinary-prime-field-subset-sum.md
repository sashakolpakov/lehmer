# How far a shorter Graeffe score controls an ordinary prime-field subset sum

For an odd prime $`p`$ let $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ and $`g=n^{-1}\ln Y_n(x)`$. For $`v\ge 3`$ put $`B(v)=v^{3/2}/\sqrt{\ln v}`$. Define the integer score

~~~math
 G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1,\qquad m\ge1,
~~~

where $`P`$ ranges over minimal polynomials of nontorsion algebraic units, $`P^{[m]}`$ raises all roots to their $`m`$th powers with multiplicity, and the norm sums absolute coefficients. There are absolute positive constants $`c,C`$ such that for every sufficiently large prime and every sufficiently small $`\lambda>0`$, one comparison $`G_m\ge e^{m\lambda}`$ yields

~~~math
 \ln Y_n(x)\ge n\big(\lambda-Ce^{-c/\lambda}\big)
 \qquad\text{whenever}\qquad
 n\le c m\, B\big(\ln(1/\lambda)\big).
 \tag{1}
~~~

The admissible ratio of widths increases over the previous logarithmic estimate by an unbounded factor of order $`\sqrt{\ln(1/\lambda)/\ln\ln(1/\lambda)}`$. For fixed $`0<\lambda\le\ln2`$ and $`R=n/m\to\infty`$, the same score comparison implies, eventually with an absolute $`c>0`$,

~~~math
                 \ln Y_n(x)\ge c\lambda m\, B(\ln R).                  \tag{2}
~~~

Both estimates apply to each eligible multiplier, including order exactly $`n`$. [Earlier logarithmic range](ordinary-binary-subset-growth-through-2600000-positions.md#the-degree-penalty-at-unrestricted-widths) · [Earlier estimate beyond a fixed ratio of widths](ordinary-subset-growth-far-beyond-one-certified-score-width.md#beyond-a-fixed-ratio-of-widths)

## The entropy of an initial segment of the same word

For sufficiently small $`g`$ the full-width transfer supplies a nontorsion unit $`\alpha`$ whose minimal polynomial vanishes at $`x`$ modulo $`p`$. Its degree $`d`$ and log Mahler measure $`H`$ satisfy $`d/n,H\le C_0g`$ and $`n^{-1}\ln Y_n(\alpha)\le g+C_0e^{-c_0/g}`$. The rank used in the transfer is at most $`ng/\ln2`$, so its multiplicative order cutoff is met throughout the range stated above. [Every-prime transfer at the full binary width](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

Let $`F_j`$ be the Shannon entropy in nats of the sum of $`j`$ independent fair bits on the first $`j`$ powers of this unit, with $`F_0=0`$. Its increments decrease. Indeed $`F_j-F_{j-1}`$ is the mutual information of the first bit with the whole sum, because conditioning on that bit leaves a scaled independent word. Adding the next independent summand decreases this mutual information. Thus every increment is at least $`\lim_{j\to\infty}F_j/j`$. The Gaussian bound on the fair collision probability gives $`F_j/j\ge H-CH e^{-c/H}`$ at every positive width by comparison with Shannon entropy. [Gaussian estimate with site retention one](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)

Put $`K=\min(n/d,1/H)`$ and $`w=d\lfloor K\rfloor`$. We have $`w\le n`$, $`wH\le d`$ and $`K\ge1/(C_0g)`$. The native entropy estimate from several prime directions gives $`F_w\ge c_1 d\,B(\ln K)`$ for sufficiently large $`K`$, since replacing $`K`$ by its integer part changes $`B(\ln K)`$ by a factor tending to one. This estimate applies to every nontorsion unit, including those whose degree decreases under powering. Keeping this prefix and then adding the lower bound for each remaining increment gives

~~~math
 \begin{aligned}
 \ln Y_n(\alpha)&\ge F_n\ge F_w+(n-w)(H-CH e^{-c/H})
 \\ &\ge nH+c_2d\,B(\ln K)-CnH e^{-c/H}.
 \end{aligned}
~~~

Here the loss $`wH\le d`$ is absorbed by the prefix term because $`B(\ln K)\to\infty`$. This uses a single native unit for the two entropy estimates. The prefix argument also appears in the density-one estimate for a missing four-word determinant. [Native fair entropy including field-degree drops](../2026-12-09/fair-binary-growth-from-several-prime-directions-at-common-precision.md) · [Prefix and limiting rate on determinant masks](../2026-12-13/the-degree-cost-of-missing-a-determinant-on-several-prime-directions.md#keeping-early-entropy-and-the-limiting-rate-in-each-progression)

Substituting the transfer bound and $`H\le C_0g`$ gives the joint estimate, with absolute constants,

~~~math
       H+c_3\frac dn B(\ln K)\le g+Ce^{-c_4/g}.
 \tag{3}
~~~

Since $`\ln K\ge\ln(1/g)-\ln C_0`$, one may replace $`B(\ln K)`$ by $`B(\ln(1/g))`$ after decreasing $`c_3`$. The bound allows sequences with both $`H`$ and $`d/n`$ tending to zero.

## Applying the estimate at a shorter index

Testing the marked polynomial at any integer $`m\ge1`$ gives $`m^{-1}\ln G_m\le H+(2d/m)\ln2`$ by multiplying the coefficient norms of its linear factors. Consequently (3) implies the simultaneous comparison

~~~math
 g+Ce^{-c_4/g}\ge
 \frac{\ln G_m}{m}
 \min\!\left(1,c_5\frac mn B(\ln(1/g))\right)
 \qquad(m\ge1).
 \tag{4}
~~~

Indeed the multiplier on the right is at most one, and its product with $`2d\ln2/m`$ is at most the degree term in (3). For (1) only $`g<\lambda`$ needs consideration. The stated width range makes the minimum in (4) equal to one by monotonicity of $`B`$. The error at $`g`$ is bounded above by the error at $`\lambda`$.

For (2), if $`g\ge R^{-1/2}`$ then $`\ln Y_n(x)\ge m\sqrt R`$, which suffices. Otherwise $`g\to0`$ and $`B(\ln(1/g))\ge B((\ln R)/2)\ge c_6B(\ln R)`$. Since $`B(\ln R)/R\to0`$ and $`e^{-c_4/g}=o(g)`$, (4) proves (2). A uniform positive exponent for arbitrary eligible multipliers would require an independent lower bound on the scores at suitable unbounded widths, or another estimate in the regime left by (3).
