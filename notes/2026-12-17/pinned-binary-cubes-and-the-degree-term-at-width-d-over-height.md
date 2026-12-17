# Pinned binary cubes and the degree term at width comparable to degree divided by height

For a nontorsion algebraic unit $`\alpha`$ of degree $`d`$, put $`H=\ln M(\alpha)`$ and $`a_i=\alpha^i`$ for $`0\le i<n`$. In the binary cube, with bitwise sum $`\oplus`$, let $`F`$ be a nonempty fiber of the ordinary endpoint $`\sum_i w_i a_i`$. Write $`e^{-r}=|F|/2^n`$ and let $`c_F`$ be its binary affine-hull codimension. For fixed $`\alpha`$ of sufficiently small $`H`$ and any choice of a largest fiber at each width,

~~~math
 H(1-Ce^{-c/H})\le
 \liminf_{n\to\infty}\frac1n\ln\frac{|F\oplus F|}{|F|}
 \le\limsup_{n\to\infty}\frac1n\ln\frac{|F\oplus F|}{|F|}\le H .        \tag{1}
~~~

The constants $`c,C>0`$ are absolute. For $`k\ge1`$, $`q=2^k`$ and $`qH`$ sufficiently small, every occupied fiber satisfies

~~~math
 r\ge nH(1-Ce^{-c/(qH)})+
       \left(1-\frac{k+1}{q}\right)c_F\ln2,\qquad c_F\ge\min(d,n).       \tag{2}
~~~

For fixed $`k`$ and $`0<a\le b`$, when $`a d/H\le n\le b d/H`$ and $`H`$ is sufficiently small in terms of $`k,a,b`$,

~~~math
 r\ge nH+\frac d2\ln(1/H)
       +\left(1-\frac{k+1}{q}\right)c_F\ln2-O_{k,a,b}(d).              \tag{3}
~~~

Separate degree estimates for peak entropy can be stronger at these widths. Equations (2) and (3) retain the height and the actual affine hull of one specified fiber. [Congruence-ideal degree bound](../2026-12-11/using-powers-of-a-congruence-ideal-to-bound-every-binary-atom.md) · [Support comparison by cancellation of common blocks](../2026-12-12/what-cancelling-shared-binary-blocks-forces-at-the-original-width.md)

## Pinning the vertices

For a uniformly random affine map $`W`$ from $`\mathbb F_2^k`$ to $`\mathbb F_2^n`$, let $`P_k(F)`$ denote the probability all vertices lie in $`F`$. Dependent directions are allowed. At site $`i`$, write $`W_i(v)=b_i+\langle h_i,v\rangle\bmod2`$ with independent uniform $`b_i\in\mathbb F_2`$ and $`h_i\in\mathbb F_2^k`$. Put $`S_h=\sum_{h_i=h}(-1)^{b_i}a_i`$. Twice the endpoint at input $`v`$ equals $`\sum_i a_i-\sum_h(-1)^{\langle h,v\rangle}S_h`$. Walsh inversion therefore fixes all $`q`$ class totals for **any prescribed tuple** of vertex endpoints. For a common endpoint $`y`$, the nonzero classes have $`S_h=0`$, and the remaining equation is $`S_0=\sum_i a_i-2y`$.

Let $`T`$ be the character torus of $`\mathbb Z[\alpha]`$, with Haar probability measure, and express characters additively in $`\mathbb R/\mathbb Z`$. Fourier inversion bounds the probability of every specified tuple by the integral over $`T^q`$ of the product over $`i`$ of $`|\sum_h\cos(2\pi\chi_h(a_i))/q|`$. Impossible tuples have probability zero. Since $`1-|\cos(2\pi v)|\ge2\|2v\|^2`$, where $`\|v\|`$ is distance to the nearest integer, and doubling preserves Haar measure, the tuple probability is at most

~~~math
 J(2/q)^q,\qquad J(s)=\int_T\exp\left[-s\sum_{i=0}^{n-1}
                                      \|\chi(a_i)\|^2\right]d\chi .     \tag{4}
~~~

The Gaussian estimate on power progressions gives $`J(s)\le\exp[-nH(1-Ce^{-cs/H})]`$ for $`0<s\le1`$ and $`H/s`$ sufficiently small. Its proof at $`s=2/Q`$ for dyadic $`Q`$ uses the powered Gaussian bound and Poisson summation. For arbitrary $`s`$ take the smallest dyadic integer $`Q\ge2/s`$ and use $`s/2\le2/Q\le s`$ and the decrease of $`J`$. [Gaussian estimate and its error](../2026-12-12/affine-boolean-cubes-in-an-ordinary-subset-sum-fiber.md#counts-at-a-unit-of-small-mahler-measure)

For the lower bound, the base and all $`k`$ directions lie respectively in the affine hull and its linear part with joint probability $`2^{-(k+1)c_F}`$. Conditional on these events the map is a uniform affine cube in the hull. Its probability of lying in a set of density $`\mu`$ there is at least $`\mu^q`$. After fixing one direction apply induction to the intersection with its translate, of mean density $`\mu^2`$, and use Jensen's inequality. The density of $`F`$ in its hull is $`2^{c_F}e^{-r}`$. Consequently

~~~math
                       P_k(F)\ge e^{-qr}\,2^{(q-k-1)c_F}.                \tag{5}
~~~

This holds for any nonempty set of words. Combining (4) and (5) proves (2). Reduction of the native endpoint into $`\mathbb Z[\alpha]/2\mathbb Z[\alpha]`$ is binary-linear of rank $`\min(n,d)`$ by the power basis. Its level set contains $`F`$.

## The XOR difference set of a largest fiber

At $`k=2`$, $`P_2(F)`$ is the XOR additive energy of $`F`$ divided by $`2^{3n}`$, since three vertices determine the fourth. Cauchy–Schwarz bounds the energy below by $`|F|^4/|F\oplus F|`$. Thus (4) gives, for sufficiently small $`H`$,

~~~math
          \frac{|F\oplus F|}{2^n}\ge \exp[4nH(1-Ce^{-c/H})-4r].         \tag{6}
~~~

For fixed $`\alpha`$ the number of ordinary endpoints is at most $`\exp(nH+O_\alpha(\ln(2n)))`$. In the order lattice their conjugate coordinates are bounded by $`n\max(1,|\sigma\alpha|)^{n-1}`$. Enlarging this box by a bounded fundamental cell and taking its volume gives the count, with each complex place counted twice in $`H`$. Hence a largest fiber has $`r\le nH+O_\alpha(\ln(2n))`$. Its XOR difference set occupies a fraction at least $`\exp[-CnH e^{-c/H}-O_\alpha(\ln(2n))]`$ of the whole word cube. Multiplying (6) by $`e^r`$ and using the upper estimate for $`r`$ gives the lower rate in (1). The upper rate follows from $`|F\oplus F|/|F|\le e^r`$.

## The finite-width bound from division points

For $`n\ge d`$, put $`L=\lfloor n/d\rfloor`$. For every integer $`K\ge1`$ and real $`s>0`$,

~~~math
 J(s)\le
  \left[\min\left\{1,C\left(\frac1K+\frac1{\sqrt{sL}}\right)\right\}\right]^d
  J\left(\frac{s}{2K^2}\right).                                        \tag{7}
~~~

Use $`\|Kv\|\le K\|v\|`$ on half the exponent and condition on $`K\chi`$. Its $`K^d`$ lifts are uniform. Every consecutive block of $`d`$ powers is an integral basis because multiplication by $`\alpha`$ is an integral automorphism. Conditional on $`K\chi`$, the character values within any such basis are independent uniform points on translates of the $`K`$-point grid. In the other half of the exponent retain the $`L`$ complete bases. Apply Hölder with exponent $`L`$ across their products. This bounds their conditional average by the $`d`$th power of

~~~math
 \sup_z \frac1K\sum_{j=0}^{K-1}\exp[-(sL/2)\|z+j/K\|^2]
       \le\min\{1,C(K^{-1}+(sL)^{-1/2})\}.
~~~

Extract at most two grid points nearest zero and compare the two decreasing tails with the Gaussian integral. Integrating the first half over $`K\chi`$ proves (7). Set $`s=2/q`$ in (7). With $`\ln^+z=\max(0,\ln z)`$, whenever $`qK^2H`$ is sufficiently small, (4) and (5) give

~~~math
 r\ge nH(1-Ce^{-c/(qK^2H)})
   +d\ln^+\!\left(\frac1{C(K^{-1}+\sqrt{q/L})}\right)
   +\left(1-\frac{k+1}{q}\right)c_F\ln2 .                              \tag{8}
~~~

In the width range of (3), choose $`K=\lfloor\kappa/\sqrt H\rfloor`$ with $`\kappa>0`$ small enough in terms of $`q`$. Then $`L\asymp_{a,b}1/H`$ and the second term is at least $`(d/2)\ln(1/H)-O_{k,a,b}(d)`$. The loss from $`nH`$ is $`O_{k,a,b}(d)`$ since $`nH\le bd`$, proving (3). A separate Gaussian calculation on progressions already retains the native rank contribution to the ordinary peak. [Power-progression bound with the rank term](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

## Transfer at a slow prime multiplier

Fix $`\gamma,\lambda>0`$, let $`p`$ be prime, take $`n=\lceil\gamma\ln p\rceil`$ and let $`x`$ have multiplicative order at least $`\lambda n`$. Let $`s_*`$ be minus the logarithm of the largest prime endpoint probability divided by $`n`$. For every sufficiently large such prime with $`s_*`$ sufficiently small, the existing inverse theorem gives a single marked nontorsion unit $`\alpha`$ with $`H=O_{\gamma,\lambda}(s_*)`$. Each prime fiber contains at most $`\exp(n\varepsilon)`$ distinct native endpoints for

~~~math
 w=\frac{(\ln2)\ln p}{8ns_*},\qquad
 \varepsilon=C(1+w)e^{-2w}=O_\gamma(e^{-c_\gamma/s_*}).
~~~

[Observed-atom lift and the number of native values per fiber](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#the-prime-and-the-original-endpoint-probabilities)

Take any prime fiber $`F`$. If all vertices land in $`F`$, their native endpoints belong to one list of size at most $`\exp(n\varepsilon)`$. Equation (4) holds for **each tuple**, including tuples with different entries. Summing over at most $`\exp(qn\varepsilon)`$ possibilities and applying (5) transfers the first inequality of (2) and equation (8) to $`F`$ after subtracting $`n\varepsilon`$ on the right, in the respective ranges of those inequalities. Here $`r`$ and $`c_F`$ refer to the actual prime fiber. The separate bound $`c_F\ge\min(n,d)`$ uses a single native endpoint and is only asserted for that case.

One can retain the larger of $`c_F`$ and $`\min(n,d)`$ in these two prime bounds. Some subset $`G\subseteq F`$ of size at least $`e^{-n\varepsilon}|F|`$ has a single native endpoint. Its affine hull lies in both the hull of $`F`$ and the level set of that endpoint modulo two. Apply (4) and (5) to $`G`$ and use $`-\ln(|G|/2^n)\le r+n\varepsilon`$. This stronger estimate for $`r`$ holds for every such prime fiber. The difference-set estimate (6) at the prime becomes

~~~math
 \frac{|F\oplus F|}{2^n}
 \ge\exp[4nH(1-Ce^{-c/H})-4r-4n\varepsilon].
~~~

For a largest prime fiber, $`r=ns_*`$. The lower bound is most effective when $`s_*`$ is close to $`H`$. For a fixed native source with minimal polynomial $`P`$, the exact transfer needs only $`P(x)=0\bmod p`$ and $`n^d e^{(n-1)H}<p`$. Every nonzero native difference then has nonzero integer norm smaller in absolute value than $`p`$, by the conjugate bounds for a signed word. At $`n=\lceil\log_2p\rceil`$ this holds eventually for every fixed $`H<\ln2`$ along primes admitting the reduction. In the case of exact transfer all the native inequalities hold without the list loss. A rate uniform over all eligible multipliers remains open.
