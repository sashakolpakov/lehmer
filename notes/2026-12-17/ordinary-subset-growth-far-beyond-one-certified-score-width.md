# Ordinary subset growth far beyond one certified score width

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`Y_n(x)`$ count the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ at a multiplier of order at least $`n`$. Write $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units, with all conjugates raised to their $`m`$th powers, counted with multiplicity. Let $`\lambda`$ be the natural log of the degree-ten Lehmer number.

**Theorem.** One comparison $`G_m\ge e^{m\lambda}`$ gives $`Y_n(x)>e^{n/55}`$ at every eligible prime with

~~~math
 n\le\frac{316(\lambda-3/160)}{2\ln2}\,m .
 \tag{1}
~~~

This includes $`n\le32m`$. For every sufficiently large $`m`$ it also holds through $`n\le36m`$. One doubling ratio $`G_{2m}>2^{-56}G_m^2`$ suffices for the hypothesis, since its winning degree at $`m`$ is at most 55 and the census gives the measure bound in that range. In the Fourier coefficient criterion with median sampled width $`L_N`$, (1) and the large-width extension also hold with $`L_N`$ in place of $`m`$. [Single-index and median criteria](a-first-drop-test-at-every-fourier-index-and-the-prime-width-it-certifies.md)

There is a lower bound at arbitrarily longer prime widths. For every fixed $`0<\lambda_1\le\ln 2`$, whenever $`\ln G_m\ge m\lambda_1`$ and $`n/m\to\infty`$,

~~~math
 \liminf \frac{\ln Y_n(x)}{m\ln(n/m)}\ge\frac{\lambda_1}{\ln2}.
 \tag{2}
~~~

The indices can vary with the primes and multipliers. A positive score threshold along unbounded widths is still needed to give a uniform exponential rate this way.

## The degree available at an input with small support

Suppose $`g=(\ln Y_n(x))/n\le1/55`$. The fixed-scale inverse gives $`n\ge256`$ and one nontorsion algebraic unit $`\alpha`$ reducing to $`x`$ with degree $`d\le(\ln p)/12`$, log measure $`H< H_0=3/160`$, and $`\ln Y_n(\alpha)\le ns`$ for $`s=1/55+10^{-7}`$. The last inequality concerns this same unit. [Fixed-scale transfer to the full native support](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations)

Each block of $`d`$ consecutive powers is an integral basis of $`\mathbb Z[\alpha]`$, since multiplication by the unit is invertible in this order. For the binary cube $`C`$ of any such basis and any finite nonempty set $`S`$ in the lattice one has $`|S+C|^{1/d}\ge|S|^{1/d}+1`$. Indeed thicken $`S`$ by a half-open fundamental parallelepiped in that basis and add another copy of the parallelepiped. The result lies in the thickening of $`S+C`$, so Brunn–Minkowski gives the inequality. Applying this to disjoint complete blocks yields $`Y_n(\alpha)\ge(1+\lfloor n/d\rfloor)^d`$. [Power-basis cube estimate](../2026-12-12/how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#combining-packets-on-the-original-positions)

Writing $`r=n/d`$, we get $`(\ln r)/r\le s`$. The initial degree bound gives $`r>12/\ln2>e`$. Since $`(\ln r)/r`$ decreases on this range and $`(\ln316)/316>s`$, we conclude $`d<n/316`$. For the last comparison use $`\ln316=8\ln2+\ln(79/64)>8(693/1000)+30/143`$. Testing the marked unit gives $`m\lambda\le\ln G_m\le mH+2d\ln2`$, proving (1). Here the Lehmer number exceeds $`147/125`$ by substitution in its polynomial, giving $`\lambda>0.162`$.

This gives an unconditional range without a score hypothesis. Since $`H<3/160<\lambda`$, the census through degree 54 and the nonreciprocal bound give $`d\ge56`$. The strict inequality $`d<n/316`$ then requires $`n>17\,696`$. Thus $`Y_n(x)>e^{n/55}`$ for every eligible input with $`n\le17\,696`$. [Degree minima](https://doi.org/10.1080/10586458.2008.10128872) · [Nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

## A coefficient-norm bound using two nonzero integer values

For any monic real integer polynomial $`Q`$ of degree $`d`$ with $`Q(1)Q(-1)\ne0`$, put $`h_Q=d^{-1}\ln M(Q)`$. Then

~~~math
 \|Q\|_1\le\sqrt{d+1}\,M(Q)(4-e^{-2h_Q})^{d/2}.
 \tag{3}
~~~

Reflect each root outside the closed unit disk to its inverse conjugate and call the resulting multiset $`w_i`$. On the unit circle $`|Q(z)|/M(Q)=\prod_i|z-w_i|`$. For $`z=e^{i\theta}`$ write $`t=|\cos\theta|`$ and choose $`a=\pm1`$ with $`\cos\theta=at`$. Conjugation symmetry and the arithmetic-geometric mean inequality give

~~~math
 \left(\frac{|Q(z)|}{M(Q)}\right)^{2/d}
 \le \frac1d\sum_i(1+|w_i|^2-2at\,\Re w_i)
 \le 2(1+t)-\frac td\sum_i |a+w_i|^2 .
~~~

Indeed $`|z-w_i||\bar z-w_i|`$ is at most the arithmetic mean of their squared moduli. Also $`\prod_i|a+w_i|=|Q(-a)|/M(Q)\ge e^{-dh_Q}`$. The last average of squares is at least $`e^{-2h_Q}`$, proving the supremum bound. Cauchy–Schwarz and Parseval give (3). Repeated roots are allowed.

Write $`\delta=d/n`$. The power-row inequality for $`u=11`$ gives a joint constraint on $`H`$ and $`\delta`$. In that construction the field index is $`e\le d`$, the stride is $`ue`$, and $`\beta=\alpha^{ue}`$ has log measure $`uH`$. Write $`j=\lfloor n/(ue)\rfloor`$. The linked power-row inequality bounds the native support below by $`Y_j(\beta)^e ((u+1)/2)^d`$, since $`ud\le n`$. At every positive width the native log support per site at $`\beta`$ is at least $`a(uH)=(1-e^{-2uH})/2`$. Consequently

~~~math
 s\ge(1/u-\delta)a(uH)+\delta\ln 6
 \ge A H+\delta\ln6,\qquad
 A=(1-11/316)\frac{1-e^{-22H_0}}{22H_0}.
 \tag{4}
~~~

Here $`ej\ge n/u-d`$, and $`a(t)/t`$ decreases. [Power-row inequality (3)](../2026-12-12/how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#combining-packets-on-the-original-positions) · [Native support at every width](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

Set $`f(y)=\ln2+\tfrac12\ln(4-e^{-2y})`$. Apply (3) to the powered polynomial at width $`m`$ of the marked unit. Its value at either sign is nonzero since the unit is nontorsion. With $`D=d/m`$ this gives

~~~math
 \frac{\ln G_m}{m}\le H+D f(H/D)+\frac{\ln(d+1)}{2m}.
~~~

The first two terms increase in $`H,D`$. Indeed $`f`$ is increasing and concave, so $`f(y)-y f'(y)\ge f(0)`$. When $`n\le36m`$, substitute $`D=36\delta`$ and $`H=(s-\delta\ln6)/A`$ to obtain an upper bound. The resulting expression increases in $`\delta`$ up to $`1/316`$. Its derivative is at least $`36 f(0)-(\ln6/A)(1+f'(0))>0`$, since $`f'(0)=1/3`$ and $`A>0.79`$. At this endpoint the substituted $`H`$ is less than $`0.01585`$ and $`D=36/316`$. The first two terms there sum to at most

~~~math
 0.01585+(36/316)(0.6932+0.589)<0.162<\lambda .
~~~

For the rational estimates, $`1-e^{-t}\ge t-t^2/2+t^3/6-t^4/24`$ at $`t=22H_0`$ proves the bound for $`A`$. Use $`\ln6>1.79`$ and $`e^{-2(0.01585)316/36}>0.756`$. Then $`\tfrac12\ln(3.244)<0.589`$. These exponential comparisons follow from the Taylor series with remainder. The lower bound for $`\ln(147/125)`$ follows by keeping the first two terms of $`2\mathop{\mathrm{arctanh}}(11/136)`$. The last term $`\ln(d+1)/(2m)`$ tends uniformly to zero in the stated range. This proves the 36-width assertion.

## Beyond a fixed ratio of widths

For (2) pass to any subsequence on which the displayed ratio is bounded above, and put $`R=n/m\to\infty`$. Then $`g=O(\ln R/R)\to0`$. The varying-scale inverse supplies a nontorsion marked unit of degree $`d=O(ng)`$, log measure $`H=O(g)`$ and $`n^{-1}\ln Y_n(\alpha)\le g+Ce^{-c/g}`$ for absolute positive constants. Testing its powered polynomial first gives $`2d\ln2\ge m(\lambda_1-H)`$. [Varying-scale inverse at the full width](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

In particular $`mH/d\to0`$. This is the absolute height of $`\alpha^m`$, which is nontorsion and must have degree tending to infinity by Northcott finiteness. Bilu's theorem gives uniform-circle equidistribution of its conjugates. Repetition in the powered polynomial leaves the empirical measure unchanged. Consequently $`\ln\|P^{[m]}\|_1\le mH+o(d)`$. For this last implication reflect the outside roots into the disk as in (3), truncate the logarithmic kernel from below, and use uniform convergence of its integrals as the test point runs over the compact circle. The limiting circle integral of the untruncated kernel is zero. Parseval costs only $`\frac12\ln(d+1)=o(d)`$. [Full truncation argument](how-many-prime-field-digits-one-short-graeffe-score-certifies.md#reading-a-slow-prime-in-the-fricke-test) · [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

It follows that $`m\lambda_1\le mH+d(\ln2+o(1))`$, so $`d\ge(\lambda_1/\ln2-o(1))m`$. The integral bases again give $`g+Ce^{-c/g}\ge (d/n)\ln(n/d)`$. The function $`z\ln(1/z)`$ increases for $`0<z<1/e`$, and $`d/n\to0`$. Substituting the lower bound on $`d`$ and using $`e^{-c/g}=o(g)`$ proves (2).
