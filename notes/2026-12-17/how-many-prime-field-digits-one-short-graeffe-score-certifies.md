# How many prime-field digits one short Graeffe score certifies

Let $`n=\lceil\log_2p\rceil`$ for an odd prime $`p`$, take $`x\in\mathbb F_p^\times`$ of order at least $`n`$, and let $`g=n^{-1}\ln Y_n(x)`$ for the ordinary binary subset count on its first $`n`$ powers. Write $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$, where $`P`$ ranges over the monic minimal polynomials of nontorsion units, the transform raises each root to its $`m`$th power with multiplicity, and the norm sums the absolute coefficients.

**Transfer to every eligible multiplier.** There are absolute $`C,c>0`$ such that for every sufficiently small $`\lambda>0`$ and every sufficiently large prime, a single integer comparison $`G_m\ge e^{m\lambda}`$ implies

~~~math
 \ln Y_n(x)\ge n\left(\lambda-Ce^{-c\ln^2(1/\lambda)}\right)
 \quad\text{if}\quad
 n\le\frac{m}{2\ln2}
       \bigl(\ln(1/\lambda)-2\ln\ln(1/\lambda)-C\bigr).                \tag{1}
~~~

The score may thus be taken at a shorter width than the prime-field word by a factor of order $`\ln(1/\lambda)`$. The error in the exponent is smaller than any fixed positive power of $`\lambda`$ as $`\lambda\downarrow0`$. This is a one-sided lower bound at the actual prime. A family of certified scores with fixed positive threshold and unbounded widths is still needed to deduce a uniform positive gap this way.

## Paying for the degree at the shorter width

For $`g`$ below an absolute threshold put $`v=\ln(1/g)`$. The observed-rank lifting theorem gives a marked nontorsion algebraic unit $`\alpha`$, of degree $`d\ll ng`$ and log measure $`H\ll g`$. Its native binary support at width $`n`$ has normalized log at most $`g+Ce^{-c/g}`$. These estimates hold at all eligible sufficiently large primes. For every integer $`u\ge1`$ with $`ud\le n`$ and $`uH\le t_0`$ the power-row bound for that same native support is

~~~math
 H-C_0H e^{-c_0/(uH)}
      +\frac dn\bigl(\ln((u+1)/2)-t_0\bigr).
~~~

Here this expression is a lower bound and all constants are absolute. The degree term comes from independent integral power bases in the rows of a single binary word. [All-prime marked lift and comparison (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) · [Power-row inequality (4)](../2026-12-12/how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#paying-for-the-pressure-error)

Choose $`u=\lfloor1/(g v^2)\rfloor`$. The two upper bounds for the marked degree and measure give $`ud/n,uH=O(v^{-2})`$. Also $`\ln((u+1)/2)\ge v-2\ln v-\ln2`$. Substitution gives

~~~math
 H+\frac dn(v-2\ln v-C)\le g+Ce^{-c v^2}.                            \tag{2}
~~~

The score of this polynomial at width $`m`$ is at most $`4^d e^{mH}`$, by multiplying the coefficient norms of its linear factors. Hence whenever $`2n\ln2/m\le v-2\ln v-C`$ we have $`m^{-1}\ln G_m\le g+Ce^{-cv^2}`$. To prove (1) one need only consider $`g<\lambda`$. In that case $`v-2\ln v`$ is at least its value at $`v=\ln(1/\lambda)`$, and the error only decreases. This proves the implication.

## Reading a slow prime in the Fricke test

For a fixed positive log threshold $`\lambda`$, let $`W_\lambda`$ be the first width $`64,128,256,\ldots`$ with $`\ln G_m<m\lambda`$, or infinity if there is none. Consider any sequence of prime marks with $`g\to0`$ and thresholds $`0<\lambda\le1`$ satisfying $`g/\lambda\to0`$. Then $`W_\lambda`$ is finite and

~~~math
 W_\lambda\le(2\ln2+o(1))\frac{ng}{\lambda\ln(1/g)} .                \tag{3}
~~~

The coefficient $`2`$ before $`\ln2`$ allows for passing to the next dyadic width. For the first omitted ordinary integer width, the same bound holds with $`\ln2+o(1)`$ in its place.

Here it helps to sharpen the coefficient estimate of the previous paragraph. For the marked $`P`$ consider widths $`m`$ satisfying $`m\asymp d/\lambda`$. The absolute logarithmic height of $`\alpha^m`$ is $`mH/d=o(1)`$. It is nontorsion, and its degree must tend to infinity by finiteness of algebraic units of bounded degree and bounded measure. Its full conjugate measure tends weakly to the uniform circle measure by Bilu's theorem. Raising the roots of $`P`$ to power $`m`$ merely repeats all conjugates the same number of times. After reflecting every outside root $`\rho`$ of $`P^{[m]}`$ to $`1/\bar\rho`$, the empirical measure of these points in the closed disk still tends to uniform circle measure. Indeed reflection is continuous at the circle and the proportion outside any annulus around the circle tends to zero. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

On the unit circle the reflected polynomial has absolute value $`|P^{[m]}(z)|e^{-mH}`$. For every $`A>0`$ the kernel $`\max(-A,\ln|z-w|)`$ is continuous on the product of the circle and the closed disk. Integrating against the empirical measures converges uniformly in $`z`$ by compactness and uniform continuity. The uniform-circle integral tends to zero as $`A\to\infty`$, since the untruncated log kernel has integral zero. Thus $`\max_{|z|=1}\ln|P^{[m]}(z)|\le mH+o(d)`$. Cauchy–Schwarz and Parseval give $`\|P^{[m]}\|_1\le\sqrt{d+1}\max_{|z|=1}|P^{[m]}(z)|`$, whence the score of this source has logarithm at most $`mH+d\ln2+o(d)`$. This argument applies to all sequences with $`m\asymp d/\lambda`$ under discussion.

For any fixed $`\epsilon>0`$ take the first dyadic width at least $`(1+\epsilon)d\ln2/(\lambda-H)`$. The marked degrees tend to infinity and $`H=o(\lambda)`$. The last estimate gives a strict failure of the threshold there for all sufficiently late marks. This bounds $`W_\lambda`$ by at most $`2(1+\epsilon)d\ln2/(\lambda-H)`$. By (2) and $`H\ge0`$ we have $`d\le(1+o(1))ng/v`$. Letting $`\epsilon`$ decrease proves (3). Applying integer ceiling instead gives the ordinary-width assertion.

At the fixed point $`i/\sqrt2`$, the Fricke error $`E_\lambda(0)`$ of the distinct-part product is comparable to $`W_\lambda^{-\pi\sqrt2/\ln2}`$ whenever $`W_\lambda`$ is finite, with absolute comparison constants. Indeed a first missing dyadic index $`J`$ has $`W_\lambda=32\cdot2^J`$ and its omitted positive tail is comparable to $`e^{-\pi\sqrt2 J}`$. Thus any sequence of slow marks as in (3) forces a lower bound of order $`(\lambda\ln(1/g)/(ng))^{\pi\sqrt2/\ln2}`$ on that modular comparison error. The argument uses the prime count to bound the error on the finite branch. A bound on the relative curvature of the unrestricted product that rules out that branch is still open. [Fricke error at the fixed point and recovery of the omission](reading-the-actual-dyadic-first-drop-from-curvature-at-the-level-two-fixed-point.md)
