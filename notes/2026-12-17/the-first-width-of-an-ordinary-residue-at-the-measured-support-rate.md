# The first width of an ordinary residue at the measured support rate

Fix a nontorsion algebraic unit $`\alpha`$ with $`M(\alpha)<2`$. At a prime $`p`$ and a root $`x\in\mathbb F_p`$ of its minimal polynomial, let $`S_j(x)`$ consist of the sums of subsets of $`1,x,\ldots,x^{j-1}`$, and put $`Y_j=|S_j(x)|`$, $`S_0=\{0\}`$. Measure $`g=(\ln Y_n)/n`$ at $`n=\lceil\log_2p\rceil`$. For a residue $`y`$ let $`T_y`$ be the least $`j`$ such that $`y\in S_j(x)`$. Its first-width generating polynomial is

~~~math
 C_{p,x}(q)=\frac1p\sum_{y\in\mathbb F_p}q^{T_y}
           =\frac1p\sum_{j\ge0}(Y_j-Y_{j-1})q^j,\qquad Y_{-1}=0 .
~~~

Every target is eventually represented, for instance by selecting only powers equal to one. Each residue contributes once, irrespective of its number of representations.

**Theorem.** Fix $`A\ge2`$. Except for $`O_{\alpha,A}(X/(\ln X)^A)`$ rational primes in each sufficiently large dyad $`X<p\le2X`$, every root $`x`$ satisfies

~~~math
 \sup_{j\ge0}|\ln Y_j-\min(jg,\ln p)|\ll_{\alpha,A}\ln\ln p .          \tag{1}
~~~

For a uniformly sampled target and all $`t\ge0`$ there is $`K=K_{\alpha,A}>0`$ such that

~~~math
             \Pr_y(|gT_y-\ln p|\ge t)
               \le\min\{1,K(\ln p)^K e^{-t/160}\}.                    \tag{2}
~~~

Consequently there is $`b_{\alpha,A}>0`$ giving the zero-free region

~~~math
 \left|C_{p,x}(r e^{i\theta})\right|\ge\tfrac12 C_{p,x}(r)
 \quad\text{when}\quad
    |\ln r|\le g/640,\qquad
    |\theta|\le b_{\alpha,A}\,g/\ln\ln p .                             \tag{3}
~~~

For every fixed $`B>0`$, at the scale of the whole word,

~~~math
 \sup_{|s|\le B}\left|C_{p,x}\big(e^{-s g/\ln p}\big)-e^{-s}\right|
             \ll_{\alpha,A,B}\ln\ln p/\ln p .                          \tag{4}
~~~

In the same range of primes a complex zero of this polynomial lies within $`O_{\alpha,A}(g\ln\ln p/\ln p)`$ of $`-g`$ in the logarithmic coordinate $`\log q`$. Its location gives the finite cyclic criterion (10) below.

The earlier large-sieve estimate bounds the missing fraction at one prescribed increment in width. Here the widths are controlled simultaneously, allowing exponential tilts of the first-width distribution in (3). In the small Salem case an all-prime theorem gives bounded fluctuations about an explicitly shifted center. [Near-full support at one increment](../2026-12-15/near-full-prime-support-after-a-logarithmic-correction-to-the-predicted-width.md) · [Salem first arrivals](../../research/lehmer-mahler-measure/first-arrival-times-and-discounted-transmission-at-salem-reductions.md)

## The native support and its rate

Put $`a_j=|S_j(\alpha)|`$, $`d=[\mathbb Q(\alpha):\mathbb Q]`$, $`H=\ln M(\alpha)`$ and $`h=\lim_{j\to\infty}j^{-1}\ln a_j`$. Submultiplicativity gives $`a_j\ge e^{hj}`$. In the map $`(u,v)\mapsto u+\alpha^jv`$ on $`S_j(\alpha)^2`$, take two pairs with the same image. Their second-coordinate difference is an algebraic integer. At each embedding with $`|\sigma\alpha|\le1`$ it is bounded by $`j`$ using the second words. At any other embedding use $`\alpha^{-j}`$ times the difference of the first words to get the same bound. Distinct second coordinates in the fiber have distance at least one in the maximum of the embedding absolute values, by the integral norm. Packing balls of radius $`1/2`$ in this real $`d`$-dimensional norm gives at most $`(2j+1)^d`$ pairs in a fiber. Thus $`a_{2j}\ge a_j^2/(2j+1)^d`$. Iterating gives

~~~math
 0\le\ln a_j-jh
    \le d\sum_{k\ge0}2^{-k-1}\ln(2^{k+1}j+1)\le d\ln(8j)
                         \qquad(j\ge1).                                \tag{5}
~~~

The native binary atom bound gives $`h\ge I(H)`$, where $`I`$ is concave, $`I(0)=0`$, and $`I(\ln2)\ge3/8`$. Hence $`H/h\le8\ln2/3`$. The native support lies in the algebraic-integer lattice in a box with embedding radii $`j\max(1,|\sigma\alpha|)^{j-1}`$. Its volume is $`O_\alpha(j^d e^{jH})`$, so $`h\le H`$ by lattice counting. [Atom inequality and concavity](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

At the natural width $`n`$, any difference of distinct native sums has a nonzero integral norm of absolute value at most $`n^d e^{(n-1)H}<p`$ eventually, because $`H<\ln2`$. Thus reduction is injective on this entire support and $`g=h+O_\alpha(\ln\ln p/\ln p)`$ uniformly in $`x`$.

## A simultaneous bound for the missing residues

Write $`L=\ln X`$, take $`J=\lceil\ln(2X)/h\rceil`$, and use every width $`j=J+k`$ with integer $`0\le k\le K_0=\lfloor L/(32h)\rfloor`$. At width $`j`$ take $`\nu_j`$ uniform on the $`a_j`$ distinct native endpoint values. Its squared mass sum is $`1/a_j\le (2X)^{-1}e^{-hk}`$. Its embedding box has volume at most $`X^2`$ for all large $`X`$, since $`(33/32)(8\ln2/3)<2`$ and $`j=O_\alpha(L)`$. For a degree-one prime ideal $`\mathfrak p`$ write $`\widehat{\nu}_{j,\mathfrak p}`$ for its reduced characteristic function. The rectangular additive large sieve in the field of $`\alpha`$ gives

~~~math
 \sum_{\substack{N\mathfrak p=p\\X\lt p\le2X}}
 \sum_{\xi\in\mathbb F_p^\times}|\widehat{\nu}_{j,\mathfrak p}(\xi)|^2
                 \ll_\alpha X e^{-hk}.                                 \tag{6}
~~~

This follows by inserting the box volume and squared mass into the bound with multiplier $`O_\alpha(V+X^2)`$. The Fourier transform has value one at zero. By Parseval, each missing point contributes $`1/p`$ to the *sum of nonzero squared Fourier coefficients*, so the missing fraction is bounded by that sum. All scalar roots arise from degree-one prime ideals outside the finitely many primes dividing the power-basis index. [Rectangular sieve, equation (2)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#a-rectangular-additive-large-sieve)

At this $`k`$, discard a rational prime if the nonzero Fourier sum at any of its marks exceeds $`L^A e^{-hk/2}`$. Equation (6) costs $`O_\alpha(X L^{-A}e^{-hk/2})`$ primes. The sum over $`k`$ costs $`O_\alpha(X L^{-A})`$ in total. At all remaining marks,

~~~math
           1-Y_{J+k}/p\le L^A e^{-hk/2}\qquad(0\le k\le K_0).          \tag{7}
~~~

Choose $`j_0=J+\lceil(2A+4)\ln L/h\rceil`$. Then $`Y_{j_0}>p/2`$ eventually. The sets $`S_{j_0}(x)`$ and $`y-x^{j_0}S_{j_0}(x)`$ intersect for every $`y`$, whence $`T_y\le2j_0`$.

For $`j\le j_0`$, use $`Y_{j_0}\le Y_j a_{j_0-j}`$ and (5). Since $`hj_0=\ln p+O_{\alpha,A}(\ln L)`$, these inequalities and $`Y_j\le\min(a_j,p)`$ bound the error from $`\min(hj,\ln p)`$ by $`O_{\alpha,A}(\ln L)`$. For $`j\ge j_0`$ use monotonicity and $`Y_{j_0}>p/2`$. Replacing $`h`$ by $`g`$ on the first interval changes the estimate by $`O_{\alpha,A}(\ln L)`$. Beyond $`j_0`$ both predicted values equal $`\ln p`$ since $`g\ge h`$. This proves (1).

For the upper tail of $`hT_y-\ln p`$, use (7) with $`j`$ just before $`(\ln p+t)/h`$. From $`J`$ to $`J+K_0`$ it gives $`O_\alpha(L^A e^{-t/2})`$, allowing a constant for rounding and for the endpoints of the dyad. Beyond this range the missing fraction is $`O_\alpha(L^A e^{-L/64})`$. The upper tail is zero for $`t>2L`$ eventually since $`T_y\le2j_0`$. Thus the latter bound is $`O_\alpha(L^A e^{-t/128})`$ throughout the remaining range. For $`j<J`$ in the upper-tail estimate one has $`t=O_\alpha(1)`$, covered by the trivial bound one. On the lower tail (5) gives at most $`O_\alpha(L^d e^{-t})`$ by bounding $`Y_{\lfloor(\ln p-t)/h\rfloor}/p`$, with zero probability for a negative upper width. Replacing $`hT_y`$ by $`gT_y`$ shifts it by $`O_{\alpha,A}(\ln L)`$ uniformly since $`T_y\le2j_0`$. Enlarging the polynomial factor gives (2).

## Tilting the target distribution

Set $`D_y=gT_y-\ln p`$. From (2), for some fixed $`K_1=K_1(\alpha,A)`$ at least half of the targets have $`|D_y|\le K_1\ln\ln p`$. Under the tilt by $`r^{T_y}`$ the relative weights are proportional to $`\exp(uD_y)`$ with $`u=(\ln r)/g`$. For $`|u|\le1/640`$ the normalizing expectation is at least $`\tfrac12 e^{-|u|K_1\ln\ln p}`$. Integration of (2) also gives

~~~math
 \mathbb E_y[e^{uD_y}\,\mathbf1_{\{|D_y|>v\}}]
          \ll_{\alpha,A}(\ln p)^K e^{-(1/160-|u|)v}.
~~~

Choose $`K_2=K_2(\alpha,A)`$ large enough that under every such tilt at least nine tenths of the mass lies in $`|D_y|\le K_2\ln\ln p`$. When $`|\theta|\le\pi g/(6K_2\ln\ln p)`$, the phases $`e^{i\theta T_y}`$ of these targets are within angle $`\pi/6`$ of $`e^{i\theta(\ln p)/g}`$. The real part after rotation is at least $`(9/10)\cos(\pi/6)-1/10>1/2`$. This proves (3).

Finally (2) implies $`\mathbb E_y |D_y|=O_{\alpha,A}(\ln\ln p)`$, and the deterministic bound on $`T_y`$ gives $`|D_y|=O_{\alpha,A}(\ln p)`$. Apply $`|e^z-1|\le |z|e^{|z|}`$ to $`z=-sD_y/\ln p`$ and multiply the expectation by $`e^{-s}`$. This proves (4) and also gives $`\mathbb E_y T_y=(\ln p)/g+O_{\alpha,A}(\ln\ln p)`$.

The constants and the onset depend on the algebraic source. In particular (3) is compatible with arbitrarily small positive observed rates along different sources. Establishing a source-independent positive lower bound for $`g`$ on the required prime-field multipliers remains open.

## A zero near the radius determined by the growth rate

The same polynomial necessarily has a complex zero $`q_*`$ satisfying

~~~math
 \big|\log q_*+g\big|\ll_{\alpha,A}g\,\frac{\ln\ln p}{\ln p},\qquad
 |\arg q_*|\gg g/\ln p .                                                \tag{8}
~~~

Use the principal branch near the positive real axis. Unlike a fit at finitely many coefficients, this conclusion concerns an actual zero of the full polynomial, for every root at every retained prime.

To prove it put $`P=\ln p`$ and $`f(v)=P^{-1}\ln C_{p,x}(e^{-vg})`$ for real $`1/2\le v\le3/2`$. For $`\epsilon=C_{\alpha,A}(\ln P)/P`$ with a sufficiently large constant, (1) gives

~~~math
                      |f(v)+\min(v,1)|\le\epsilon .                     \tag{9}
~~~

Indeed there are $`O_\alpha(P)`$ nonzero coefficients and $`Y_j-Y_{j-1}\le Y_j`$. Each term before division by $`p`$ is bounded by a fixed power of $`P`$ times $`\exp(\min(jg,P)-v jg)`$. The latter exponential is at most $`\exp((1-v)_+P)`$. For the lower bound use both the constant coefficient $`1/p`$ and at least half the targets at $`T_y\le j_0`$, where $`g j_0=P+O_{\alpha,A}(\ln P)`$.

Suppose $`C_{p,x}(e^{-gw})`$ is zero-free on $`|w-1|<R`$ with $`R\le1/4`$. Its normalized holomorphic logarithm $`G=P^{-1}\log C_{p,x}(e^{-gw})`$ can be taken real on the real diameter, so $`G(v)=f(v)`$ there. Positivity of the coefficients gives $`\Re G(w)\le f(\Re w)`$. Thus $`\Re(G(w)-G(1))\le M=R+2\epsilon`$. The function $`(G-G(1))/(2M-G+G(1))`$ maps the disk to the closed unit disk and vanishes at its center. Schwarz's lemma bounds its modulus by $`1/2`$ on the disk of radius $`R/2`$. Hence $`|G-G(1)|\le2M`$ there, and Cauchy's estimate gives $`|G''|\ll M/R^2`$ on the disk of radius $`R/4`$.

Take $`\delta=8\epsilon`$. If $`R<4\delta`$ the desired bound on a zero-free radius already holds. Otherwise the centered second difference of $`f`$ at $`1-\delta,1,1+\delta`$ is at least $`\delta-4\epsilon=\delta/2`$ by (9). Integrating the second derivative bounds that difference by $`O(\delta^2 M/R^2)`$. Since $`M\ll R`$, every such zero-free radius is $`O(\epsilon)`$. For all sufficiently large $`p`$ this forces a zero at $`|w-1|=O(\epsilon)`$. Its image gives the first inequality in (8). For the second, a polynomial of degree $`D`$ with nonnegative coefficients cannot vanish when $`D|\arg q|<\pi`$: after rotation all its nonzero terms lie in an open half-plane. Here $`D\le2j_0`$ and $`g j_0\sim P`$.

This gives a sufficient gap criterion stated solely in terms of finite cyclic groups. For example, put $`\omega(p)=\ln\ln\ln p`$ for sufficiently large $`p`$. It would suffice to find one fixed $`\delta>0`$ such that on a density-one set of primes, for every square $`x`$ of order greater than $`\sqrt p`$, the polynomial $`C_{p,x}`$ has no zero in

~~~math
       e^{-\delta}<|q|<1,\qquad
            |\arg q|\le\omega(p)\frac{\ln\ln p}{\ln p}.                 \tag{10}
~~~

Indeed, if the gap fails, choose a fixed unit $`\alpha=\gamma^2`$ of sufficiently small positive measure with $`h<\delta`$. Degree-one reductions of $`\gamma`$ give a positive proportion of primes with a reduction $`x`$ of $`\alpha`$ that is a square of order greater than $`\sqrt p`$ in every large dyad. The order sieve costs $`O((\ln M(\gamma))X)+o_\gamma(X)`$ out of total degree-one ideal weight asymptotic to $`X`$; one chooses $`\gamma`$ before sending $`X`$ to infinity. Removing the exceptional rational primes in the theorem preserves a positive proportion. At these marks $`g\to h>0`$. Formula (8) puts a zero in (10), since $`\omega(p)\to\infty`$. A bound of the form (10) for the indicated prime-field inputs remains open. [Square marks and the order sieve](ordinary-and-reflected-subset-sums-at-the-width-determined-by-the-original-rate.md#the-original-word-and-the-order-restriction)

## Counting zeros in annular sectors at every prime

There is also a finite-field bound with absolute constants, independent of any algebraic source. Take any prime, any multiplier $`x\ne0`$ and the same first-width polynomial. Let $`D=\max_y T_y`$. For an angular arc $`I`$ in radians and $`t>0`$, let $`N(I,t)`$ count its zeros with argument in $`I`$ and $`e^{-t}\le|q|\le e^t`$, with multiplicity. Then

~~~math
 \left|\frac{N(I,t)}{D}-\frac{|I|}{2\pi}\right|
 \ll \sqrt{\frac{\ln p}{D}}+\frac{\ln p}{tD}.                          \tag{11}
~~~

Indeed $`pC_{p,x}`$ has constant coefficient one, positive integer leading coefficient and sum of coefficients $`p`$. Its maximum modulus on the unit circle is exactly $`p`$. The Erdős–Turán angular discrepancy theorem gives the square-root term before the radial restriction. Jensen's formula for this polynomial and its reverse gives $`\sum_{C_{p,x}(q)=0}|\ln|q||\le2\ln p`$, so restriction to the annulus costs at most $`2\ln p/t`$ roots. [Angular discrepancy theorem](https://doi.org/10.1080/00029890.2019.1546078)

The size of $`D`$ has a direct relation to the original binary sums. Padding the last block in a word of length $`D`$ to width $`n`$ gives $`p=Y_D\le Y_n^{\lceil D/n\rceil}`$. Thus $`D\ge(\ln p)/g-n`$. In particular, when $`g\le(\ln2)/4`$, we have $`\ln p/D\le2g`$. There are absolute $`B_0,c_0,C_0>0`$ such that for every point $`z`$ of the unit circle and every $`B_0\sqrt g\le r\le1/4`$,

~~~math
 c_0 D r\ \le\ \#\{q:C_{p,x}(q)=0,\ |q-z|\le r\}\ \le\ C_0 D r .     \tag{12}
~~~

For the lower bound take $`t=r/4`$ and angles within $`r/4`$ of $`\arg z`$ in (11). This annular sector lies in the disk of radius $`r`$ about $`z`$, and the error is $`O(\sqrt g+g/r)`$. A sufficiently large absolute $`B_0`$ makes it less than half the main term. For the upper bound the disk subtends an angle of length $`O(r)`$ at zero, and the angular discrepancy alone suffices. Thus if $`g\to0`$, disks of radius $`B_0\sqrt g`$ about **every** point of the unit circle contain $`\gg (\ln p)/\sqrt g`$ zeros, including at the positive real direction. The finer location in (8) uses the support estimates for the indicated reductions.
