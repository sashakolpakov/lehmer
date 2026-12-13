# The Paley operator on differences inside an ordinary collision

Let $`x\ne0`$ in $`\mathbb F_p`$, where $`p`$ is an odd prime. Put $`n=\lfloor\log_2 p\rfloor`$ and let $`Y`$ be the number of distinct binary subset sums of $`1,x,\ldots,x^{n-1}`$. Pick two independent fair words conditional on having equal sums. Number positions from zero. Let $`w`$ be the law of the difference of the odd-position readings, with their leading $`x`$ removed. When that difference is $`z`$, the even-position readings differ by $`-xz`$. This law weights all ordered pairs of colliding words equally, including identical words.

Let $`\chi_p`$ be the quadratic character, extended by zero at zero. Define the signed adjacency operator on $`L^2(w)`$ by
```math
 (T_p f)(u)=\sum_v\chi_p(u-v) w(v) f(v).
```
For $`p\equiv1\bmod4`$ this is the signed Paley graph on the collision differences. Its fourth moment has an entirely finite description. For independent samples $`U,W,Z`$ of law $`w`$, put
```math
 C_4=\mathop{\rm tr}((T_p^*T_p)^2)
 =\mathbb E_{U,W}\left|\mathbb E_Z\chi_p((Z-U)(Z-W))\right|^2 .
```
The identity follows by taking the squared Hilbert–Schmidt norm of $`T_pT_p^*`$. In particular $`\|T_p\|^4\le C_4`$.

## A finite graph restriction

For every fixed $`0<\epsilon<1`$, Lehmer's conjecture is equivalent to the following assertion. There is a $`\kappa>0`$ such that $`Y\ge e^{\kappa n}`$ for every sufficiently large prime $`p\equiv1\bmod4`$ and every nonsquare $`x`$ of multiplicative order greater than $`p^{1/3}`$ satisfying
```math
                 w(0)\le Y^{-1+\epsilon},\qquad C_4\le Y^{-1+\epsilon}.
```
For example one may fix $`\epsilon=1/100`$. The second test implies that for **every** two subsets $`A,B`$ simultaneously,
```math
 \left|\sum_{u\in A,v\in B}w(u)w(v)\chi_p(u-v)\right|
 \le Y^{-(1-\epsilon)/4}\sqrt{w(A)w(B)} .
```
This is the operator norm bound applied to the two indicators. It controls the difference between the square and nonsquare edge weights. In particular every monochromatic subset has mass at most $`Y^{-(1-\epsilon)/4}+w(0)`$, since $`w(0)`$ is the peak of the law as shown below.

## An unweighted graph on the ordinary subset sums

There is a version using just the set of distinct residues. Write $`A_j=S_j(x)`$ and $`Y_j=|A_j|`$. For distinct residues use the two Paley edge colors given by the sign of their difference. Taking $`\chi_p(0)=0`$, compute
```math
 B_j=\frac{1}{Y_j^4}\sum_{u,v\in A_j}
                 \left(\sum_{z\in A_j}\chi_p((z-u)(z-v))\right)^2 .
```
The diagonal $`u=v`$ gives $`B_j\ge(1-1/Y_j)^2/Y_j`$. Thus $`1/Y_j`$ is a lower scale determined solely by the number of vertices.

Fix $`0<\theta\le1`$ and **any** continuous $`F:(0,\log2]\to(0,1)`$. In the finite graph restriction above one can replace the tests on $`w(0),C_4`$ with the simultaneous ordinary-prefix tests
```math
 B_j\le Y_j^{-1+F(\log Y_j/j)}
 \qquad(\lceil\theta n\rceil\le j\le n).
```
For instance $`\theta=1/2`$ and $`F(r)=e^{-1/r}`$ give one explicit test entirely on the ordinary sets. One can instead impose these tests in addition to the two conditional tests. Every contiguous block of $`j`$ powers has the same fourth moment as the prefix, since multiplying all differences by a fixed nonzero scalar leaves the two-edge product character unchanged.

To prove the converse, choose a fixed power-stable small unit as before with $`0<H<(\log2)/2`$. At each prefix width all native ordinary endpoint sets transfer injectively. Put the uniform measure on the native set $`A_j`$. In the two-edge estimate below, each nonzero edge has norm at most $`\exp(jH+O_\beta(\log n))`$ and the product bound is $`M\le\exp(2jH+O_\beta(\log n))\le X^{1+o(1)}`$ for $`X=2^n`$. For distinct fixed endpoints the Pell argument bounds each squareclass fiber by $`\exp(o_\beta(n))`$, uniformly in $`j`$. Uniformity follows from the common archimedean bound at width $`n`$ and the bounded degree of the quadratic extensions. Hence the sum of squared class masses is at most $`\exp(o_\beta(n))/Y_j`$. Coincident endpoints have total weight $`1/Y_j`$. By the same quadratic large sieve, for every $`\eta>0`$,
```math
 \sum_{X\le p<2X}\ \sum_{\substack{\mathfrak p\mid p\\ f(\mathfrak p/p)=1}}
                 Y_j B_j(\mathfrak p)\ll_{\beta,\eta}X^{1+\eta}.
```
Here the native $`Y_j`$ is common to all the reductions. The ordinary binary atom bound gives $`\log Y_j/j\ge I(H)>0`$ uniformly in $`j`$, and this ratio is at most $`\log2`$. The minimum $`f_\beta`$ of $`F`$ on this compact subinterval is positive. A failing prime contributes more than $`Y_j^{f_\beta}\ge\exp(\theta n I(H)f_\beta)`$ to the sum for that width. Choose $`\eta`$ strictly smaller than $`\theta I(H)f_\beta/\log2`$ and sum the exception counts over at most $`n`$ widths. The result is $`O_{\beta,F,\theta}(X^{1-\delta})`$ exceptional rational primes for some $`\delta>0`$. This leaves a positive density of the high-order nonsquare primes selected for each small source. At these primes $`Y_n\le\exp(nH+O_\beta(\log n))`$. Arbitrarily small fixed $`H`$ would contradict any absolute positive lower bound on the growth rate. The forward direction again follows from the ordinary all-prime criterion. [Finite-field criterion](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)


On the restricted family with constant tolerance $`1/100`$, the remaining growth assertion is equivalently a bound $`B_n\le p^{-c_0}`$ for an absolute $`c_0>0`$. Indeed the diagonal forces $`Y_n\ge (1-1/Y_n)^2/B_n\ge 1/(4B_n)`$. Conversely exponential growth together with the prefix test at $`j=n`$ gives the absolute bound on $`B_n`$. The prime average below gives an exponent depending on the algebraic source.

## A quantitative bound at a fixed algebraic unit

Fix a nontorsion algebraic unit $`\beta`$ with $`K=\mathbb Q(\beta)=\mathbb Q(\beta^2)`$. Put $`d=[K:\mathbb Q]`$, $`H=\log M(\beta)`$ and $`h=2H`$. Define $`v_h=\sqrt{1-e^{-2h}}`$, $`I(h)=v_h\mathop{\rm arctanh}(v_h)-h`$, and
```math
 b(H)=\frac{2I(2H)-2H}{2\log2}
             -\max\left(0,\frac{2H}{\log2}-1\right).
```
Suppose $`0<H<\log2`$. For any $`c,\delta>0`$ with $`4c+\delta<b(H)`$, all but $`O_{\beta,c,\delta}(X^{1-\delta})`$ rational primes in $`[X,2X)`$ satisfy $`\|T_p\|\le p^{-c}`$ at **every** degree-one reduction of $`\beta`$. In particular $`b(H)>0`$ throughout $`0<H\le(\log2)/2`$, because $`I(h)>h/2`$ in this range. As $`H\downarrow0`$ one has $`b(H)=H/\log2+O(H^2)`$. [Largest binary atom and expansion of the exponent](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For Lehmer's degree-ten Salem number one may take $`c=1/32`$ and $`\delta=1/100`$. Its root lies between $`47/40`$ and $`1177/1000`$, by the opposite signs of its polynomial and uniqueness of the root above one. Write $`a=1-(40/47)^4`$ and $`t=177/1000`$. The positive series for $`I`$ bounds $`2I(2H)-2H`$ below by $`a+a^2/6+a^3/15-2(t-t^2/2+t^3/3)`$. This exceeds $`(4/32+1/100)(2\cdot7/10)`$, while $`\log2<7/10`$ and $`(1177/1000)^2<2`$. The square generates the full field since a nontrivial relative conjugate would be the negative of the Salem number, giving a second conjugate outside the unit circle. [Exact calculations](verify_paley_collision_operator.py) · [Smyth's Salem number survey](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey0814.pdf)

### Transfer of the conditional distribution

Set $`m=\lfloor n/2\rfloor`$, $`l=n-m`$, $`y=\beta^2`$. Write $`v_j`$ for the difference law of two independent fair binary sums of length $`j`$ at $`y`$, and $`Q`$ for the collision probability of ordinary words at $`\beta`$ at width $`n`$. Over $`K`$ the conditional law satisfies
```math
 w(z)=v_m(z)v_l(-\beta z)/Q,\qquad
 q_m:=\max_z w(z)=w(0)=v_m(0)v_l(0)/Q.
```
Indeed a difference law takes its largest value at zero by Cauchy–Schwarz. The same identity works over the finite field. Each embedding coordinate of a native ordinary endpoint lies in a box of side $`O(n)\max(1,|\sigma\beta|^{n-1})`$, counting each complex embedding pair as two real coordinates. Distinct algebraic integers in a common cell of side $`1/3`$ would have all conjugate differences smaller than one, in conflict with their positive integral absolute norm. Counting cells gives $`Y_{\rm native}\le\exp(nH+O_\beta(\log n))`$. Cauchy–Schwarz bounds $`Q`$ below by its reciprocal. Since $`\log M(y)=h`$, the largest-atom estimate for the fair word at $`y`$ gives $`v_j(0)\le e^{-jI(h)}`$. Therefore
```math
 q_m\le\exp[-m(2I(h)-h)+O_\beta(\log(2m))].
```
Every nonzero ordinary signed difference has absolute norm at most $`n^d e^{(n-1)H}`$. The difference of two odd-lane differences satisfies the same bound with $`2n`$ in the polynomial prefactor. Both bounds are below $`p`$ eventually. At every degree-one reduction the ordinary collision event and the conditional weights thus agree exactly with their native values. For each fixed width these weights are independent of the prime.

### Two edges and a Pell equation

Fix distinct $`u,w'`$ in the native support. Uniformly in this pair and in nonzero squareclasses $`\omega`$ of $`K`$,
```math
 \Pr((Z-u)(Z-w')\in\omega)\le q_m\exp(o_\beta(m)).
```
Indeed all square roots of the indicated nonzero products belong to the same extension $`L/K`$ of degree at most two, including $`L=K`$ for the square class. The algebraic integers
```math
 s_\pm=2z-u-w'\ \pm 2\sqrt{(z-u)(z-w')}
```
satisfy $`s_+s_-=(u-w')^2\ne0`$. The ideal $`(s_+)`$ divides $`((u-w')^2)`$ in $`L`$. The latter ideal has norm $`N\le\exp(O_\beta(m))`$. An ideal of norm $`N`$ in a field of degree at most $`2d`$ has at most $`\tau(N)^{2d}=\exp(o_\beta(m))`$ ideal divisors, by the rational divisor bound. This estimate is uniform in $`L`$.

All conjugates of $`s_+`$ are bounded by $`\exp(O_\beta(m))`$ from the formula and below by $`\exp(-O_\beta(m))`$ from its nonzero integral norm. Each possible ideal has at most $`(1+m)^{O_\beta(1)}`$ generators in this region. Indeed ratios of generators are units. Their logarithmic embedding vectors, modulo roots of unity, are separated uniformly in bounded degree. This follows from finiteness of monic integral polynomials of bounded degree and bounded measure and Kronecker's theorem. The torsion multiplicity is also bounded in bounded degree. Pack these vectors in a box of side $`O_\beta(m)`$. Finally $`s_+`$ determines $`z`$, since $`s_-=(u-w')^2/s_+`$. This leaves $`\exp(o_\beta(m))`$ middle vertices, each of weight at most $`q_m`$.

### Prime average

Apply the quadratic large sieve to the inner square defining $`C_4`$ **before averaging the endpoints**. For a distinct fixed pair the nonzero two-edge products have norm at most $`M=\exp(2mh+O_\beta(\log m))`$. Every individual nonzero edge has norm at most $`\exp(mh+O_\beta(\log m))<p`$ eventually, so the prime divides none of these products even when $`M>p`$.

Choose a fixed finite set $`S`$ including all dyadic and infinite places such that the ring of $`S`$-integers is principal. Index each product by its squarefree ideal $`\mathfrak b`$ of odd valuations outside $`S`$, of norm at most $`M`$. The quadratic Hecke family of Goldmakher and Louvel represents the character at $`\mathfrak b`$ by a residue symbol of an element having those same valuation parities outside $`S`$. The ratio with the actual product is a square times an $`S`$-unit since the localized ring is principal. There are only finitely many such unit classes modulo squares. Hence the actual residue character agrees at the primes considered with the ideal-family character times a fixed twist from a finite list. Each pair of ideal and twist specifies at most one field squareclass. [Goldmakher and Louvel, section 2 and Theorem 1.1](https://arxiv.org/pdf/1112.1642)

Use the nonnegative masses of the nonzero product classes as coefficients. Their total is at most one and their squared sum at most $`q_m\exp(o_\beta(m))`$ by the Pell count. The quadratic large sieve bounds the sum of squared character sums over squarefree ideals of norm at most $`2X`$ by $`O_{\beta,\nu}((XM)^\nu(X+M))`$ times the squared coefficient sum for any $`\nu>0`$. Restrict to the degree-one prime rows and use Cauchy–Schwarz over the finitely many twists. The bound is uniform over each pair of distinct native endpoints. Average it with their native weights. The coincident endpoints contribute at most $`O_\beta(Xq_m)`$. There are at most two widths on the interval, and $`m=\log X/(2\log2)+O(1)`$. Together these give, for every $`\eta>0`$,
```math
 \sum_{X\le p<2X}\ \sum_{\substack{\mathfrak p\mid p\\ f(\mathfrak p/p)=1}}
              C_4(\mathfrak p)\ll_{\beta,\eta} X^{1-b(H)+\eta}.
```
Each prime violating the norm bound contributes at least $`(2X)^{-4c}`$ from one of its reductions. Take $`\eta<b(H)-4c-\delta`$ to get the stated exception bound. [Quadratic large sieve over number fields](https://arxiv.org/pdf/1112.1642)

### Sharpness relative to the conditional distribution

Write $`D_w=\sum_z w(z)^2`$, the probability that two independent samples of the conditional difference coincide. The previous proof gives a stronger intrinsic estimate. For distinct fixed endpoints each nonzero squareclass has at most $`\exp(o_\beta(m))`$ middle vertices. Cauchy–Schwarz within each class therefore bounds the sum of squared class masses by $`\exp(o_\beta(m))D_w`$. The total weight of coincident endpoints is exactly $`D_w`$. Also, the terms $`U=W`$ in the fourth trace give the deterministic inequality
```math
 C_4\ge\sum_z w(z)^2(1-w(z))^2\ge(1-q_m)^2 D_w .
```
For a fixed source with $`2H\le\log2`$ and any $`0<\gamma<1`$, on the width interval $`X=2^n`$, $`X\le p<2X`$, all but $`O_{\beta,\gamma}(X^{1-\gamma/2})`$ primes satisfy at every degree-one reduction
```math
                 (1-q_m)^2D_w\le C_4\le X^\gamma D_w .
```
Indeed $`M\le X^{1+o(1)}`$ here. Apply the large sieve with the sharper squared coefficient sum, divide the prime sum by the common native $`D_w`$, and absorb its remaining subpower factors into $`X^{\gamma/2}`$. This identifies the fourth moment on the exponential scale even when the masses on individual vertices differ.


### Consequence for the finite restriction

Lehmer implies the lower bound on the ordinary subset-sum count throughout the order range of the finite restriction, by the all-prime binary criterion. Conversely, if the gap fails, the descent and nonsquare selection give sources of arbitrarily small fixed $`H>0`$ and a positive density of primes for each source with the indicated order and sign conditions. For each source $`\log Y\le nH+O_\beta(\log n)`$. The two exponents $`(2I(2H)-2H)/2`$ and $`b(H)\log2`$ are both $`H+O(H^2)`$. Given $`\epsilon,\kappa`$, choose $`H<\kappa`$ so small that both exponents exceed $`(1-\epsilon/2)H`$. The peak bound gives the first finite test eventually. In the prime average take the threshold $`p^{-(1-3\epsilon/4)H/\log2}`$ for $`C_4`$. Markov's inequality gives at most $`O_{\beta,\epsilon}(X^{1-\delta'})`$ exceptions for some $`\delta'>0`$. The threshold is eventually below $`Y^{-1+\epsilon}`$. This leaves a positive density of selected primes passing both tests and violating the proposed exponential growth. The prime limit is taken for the fixed source. [All-prime binary criterion](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap) · [Descent preserving the measure](which-position-permutations-preserve-all-ordinary-binary-collisions.md#descent-and-the-prime-criterion) · [Simultaneous nonsquare and order selection](how-long-consecutive-multiples-stay-in-the-signed-even-lane.md)

For perspective, the Hilbert–Schmidt identity gives $`|\mathop{\rm supp}w|\,\|T_p\|^2\ge1-\sum_z w(z)^2`$. The odd-lane differences fit in an embedding box containing at most $`\exp(nH+O_\beta(\log n))`$ algebraic integers. Thus the norm is at least $`\exp(-nH/2-O_\beta(\log n))`$ for all sufficiently large degree-one reductions of a fixed small source. The upper and lower bounds both put the decay exponent on the scale of $`H`$. Proving a positive absolute growth rate for $`Y`$ on the restricted finite graphs remains open.

### Allowing the tolerance to shrink with the observed growth

One can also fix any integer $`k\ge1`$ and use the tolerance $`\epsilon=(\log Y/n)^k`$ in the two tests. The forward implication still follows from the ordinary bound. For the converse, put $`r=\log Y/n`$. At a power-stable small source the sharper fair collision estimate gives absolute $`a,C>0`$ with
```math
 H(1-Ce^{-a/H})\le r\le H+O_\beta(\log n/n),\qquad
 \log q_m\le -nH(1-Ce^{-a/H})+O_\beta(\log n).
```
The first lower bound uses $`Y\ge1/Q`$ and the scalar estimate at $`\beta`$. The peak estimate uses it at $`\beta^2`$ in each lane and divides by $`Q\ge1/Y`$. Change the absolute constants to cover both applications. [Fair collision estimate, equation (3) at retention probability one](the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)

Choose a fixed source of sufficiently small $`H`$ that $`r\ge H/2`$ and $`Ce^{-a/H}<(H/2)^k/8`$. In the preceding intrinsic trace estimate take $`\gamma=H(H/2)^k/(8\log2)`$, and use $`D_w\le q_m`$. Outside the resulting prime exceptions, both statistics are eventually at most $`\exp[-nH(1-(H/2)^k/2)]`$. Since $`(1-r^k)r\le(1-(H/2)^k)(H+o(1))`$, this upper bound is below $`Y^{-1+r^k}`$. The selected primes still have positive density at the fixed source. Thus a putative failure survives a tolerance smaller than any *prescribed* power of the observed small rate, by choosing $`k`$ larger. The growth conclusion in the finite restriction remains to be proved.
