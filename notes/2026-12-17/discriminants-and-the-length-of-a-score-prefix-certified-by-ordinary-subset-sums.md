# Discriminants and the length of a score prefix certified by ordinary subset sums

Write $`b_L`$ for the smallest number of distinct sums of subsets of $`1,\alpha,\ldots,\alpha^{L-1}`$ over nontorsion algebraic units. This is an exact finite cyclic quantity at every width, with explicit prime dyads and four ordinary readings available at large widths. Write $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$ over the same minimal polynomials, powering roots with multiplicity. Logs without subscripts are natural. [Prime-field recovery of the minimum](exact-finite-binary-minima-at-nearly-full-width.md)

**Theorem.** If $`1\le m\le L`$, then

~~~math
 \frac{\log G_m}{m}
 \ \ge\ \frac{\log b_L}{L}
        -\frac{2}{\sqrt e}\sqrt m\,2^{-L/m}.                            \tag{1}
~~~

If a minimizer $`P`$ of degree $`d`$ and discriminant $`D`$ has $`\log G_m/m\le\log2`$, the factor $`\sqrt m`$ can be replaced by $`\sqrt{d/|D|^{1/d}}`$. Thus if $`\log b_{km}/(km)\ge\log G_m/m+\epsilon`$ with $`k\ge1`$ integral and $`\epsilon>0`$, every minimizing polynomial satisfies

~~~math
                    |D|^{1/d}\le\frac{4d}{e\epsilon^2}\,4^{-k}.          \tag{2}
~~~

In particular a fixed positive margin in the ordinary counts certifies twice the former asymptotic prefix length. If $`\log b_L/L\ge t+\epsilon_L`$ with $`0<t<\log2`$, $`0<\epsilon_L\le1`$ and $`\log(1/\epsilon_L)=o(\log L)`$, put

~~~math
       k_L=\left\lceil \tfrac12\log_2 L
                         +\log_2(2/(\sqrt e\,\epsilon_L))\right\rceil .
~~~

At sufficiently large $`L`$, every $`1\le m\le\lfloor L/k_L\rfloor`$ satisfies $`G_m\ge e^{tm}`$. This length is $`(2+o(1))L/\log_2 L`$. The box estimate gives $`L/\log_2(8L)`$ without spending any margin. [Box transfer and the normalized Fricke lower bound](all-prime-fricke-lower-bounds-from-ordinary-binary-subset-counts.md#one-ordinary-binary-count-gives-a-score-prefix)

## Volume in the integral power basis

It suffices to handle $`s=\log G_m/m\le\log2`$, since $`b_L\le2^L`$. Every winner satisfies $`ms\ge d\log2+mH`$ with $`H=\log M(P)>0`$. In particular $`d\le m\le L`$. For a root $`\alpha`$ of $`P`$ let $`C`$ have as columns the integral coordinates of $`\alpha^j`$ for $`0\le j<L`$ in the basis of the first $`d`$ powers. The zonotope $`Z=C[0,1]^L`$ contains the unit cube from the first $`d`$ columns. The unit cubes translated to the distinct binary sums have disjoint interiors and lie in $`2Z`$. Thus the number of sums is at most $`2^d\mathrm{vol}(Z)`$.

By the zonotope volume formula and Cauchy–Binet, the volume is the sum of absolute maximal minors of $`C`$ and is at most $`\binom Ld^{1/2}\det(CC^{\mathsf T})^{1/2}`$. Multiplying $`C`$ on the left by the square Vandermonde matrix of the conjugates produces their rows of $`L`$ powers. Each has Euclidean norm at most $`\sqrt L\max(1,|\sigma\alpha|)^{L-1}`$. The absolute determinant of the square Vandermonde is $`\sqrt{|D|}`$. Hadamard on the row Gram matrix gives

~~~math
        b_L\le \frac{2^d}{\sqrt{|D|}} \binom Ld^{1/2} L^{d/2}
                           e^{(L-1)H}.
~~~

[Zonotope volume and Gram estimate in the integral power basis](../2026-12-16/ordinary-binary-growth-at-a-square-and-fifth-power-coverage-violation.md#using-the-power-basis-zonotope-at-the-covered-multiplier)

Set $`z=d/L`$ and $`A=2\sqrt e\sqrt{d/|D|^{1/d}}`$. Since $`\binom Ld\le(eL/d)^d`$, the last display gives $`\log b_L/L\le H+z\log(A/z)`$. On the other hand $`s\ge H+z(L/m)\log2`$. Subtraction and the maximum of $`z\log(c/z)`$ over $`z>0`$ give

~~~math
       \frac{\log b_L}{L}-s
          \le z\log\!\left(\frac{A\,2^{-L/m}}z\right)
          \le \frac{A}{e}\,2^{-L/m}.
~~~

The nonzero integral discriminant has magnitude at least one. This proves (1) and (2). The prefix statement follows since $`\sqrt m\,2^{-L/m}`$ is increasing in $`m`$.

## An all-prime bound after integrating over thresholds

At an odd prime $`r`$ let $`B_r(t)`$ be the unnormalized level-two Fricke sum for the odd indices with $`\log G_m/m\ge t`$, with pole $`q^{-1}`$, product exponent 24 and height $`w=2\pi/\sqrt2`$. Set

~~~math
                 \mathcal B_r=\int_0^{\log2} B_r(t)\,dt.
~~~

This is already a single logarithmic observable. Its polar contribution is $`(\log2)w(1-1/r)`$ and the factor at odd $`m`$ has exponent $`24a_m`$ with $`a_m=\min(\log2,\log G_m/m)`$. Termwise integration at fixed $`r`$ follows from absolute convergence and the uniform bound on the exponents. Write $`u_j=\min_{1\le m\le j,\ m\ {\rm odd}}a_m`$, with $`u_0=\log2`$. For $`F_r(y)=y\log(1+r/y)`$, $`F_r(0)=0`$ and $`F_r(\infty)=r`$, one has

~~~math
             \mathcal B_r\asymp
             \sum_{j\ge0}(F_r(j+1)-F_r(j))\,u_j.                         \tag{3}
~~~

Indeed the all-prime bound gives $`B_r(t)\asymp F_r(M(t))`$ with absolute constants, where $`M(t)`$ is the first omitted odd index or infinity. The increments of $`F_r`$ are nonnegative and sum to $`r`$. The set of thresholds for which $`M(t)>j`$ has length $`u_j`$. Tonelli gives (3) including the full-selector case. At fixed $`t`$ the prime mean $`B_r(t)/(r-1)`$ tends to $`6\log2`$ for $`t\le h_0=\inf_P\log M(P)`$ and to zero for $`t>h_0`$. It is uniformly bounded by the all-prime estimate. Since a quadratic unit already gives $`h_0<\log2`$, dominated convergence yields $`\mathcal B_r/(r-1)\to (6\log2)h_0`$. [Full and finite Fricke alternatives](fricke-averages-at-prime-orders-and-a-concavity-test-for-a-positive-gap.md) · [Uniform all-prime bound](all-prime-fricke-lower-bounds-from-ordinary-binary-subset-counts.md#a-bound-at-every-prime)

There is a direct lower bound from one finite cyclic width. At every integer $`L\ge r/2`$,

~~~math
        \frac{\mathcal B_r}{r-1}\ge\frac12
        \left(\frac{\log b_L}{L}-
               \frac2{\sqrt e}\sqrt{r/2}\,2^{-2L/r}\right)_+ .          \tag{4}
~~~

For each threshold up to the positive part in (4), formula (1) certifies all odd $`m\le r/2`$. Thus $`r\le2M(t)`$, where the all-prime estimate gives $`B_r(t)>(r-1)/2`$. At other thresholds the sum is positive. Integrating proves (4). No positive lower limit for the right side is established here.
