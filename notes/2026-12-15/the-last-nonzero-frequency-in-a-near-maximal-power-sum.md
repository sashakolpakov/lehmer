# The last nonzero frequency in a near-maximal power sum

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit $`\alpha`$, let $`d=\deg P`$, and write $`H=\log M(P)`$. At any prime $`p`$ with a scalar root $`x`$ of $`P`$, put $`n=\lceil\log_2p\rceil`$ and $`e(t)=\exp(2\pi it)`$. For $`0<a<1`$ count **all** frequencies in the original prime field,

~~~math
 N_{p,x}(a)=\#\left\{\xi\in\mathbb F_p:
        \left|\sum_{i=0}^{n-1}e(\xi x^i/p)\right|\ge(1-a)n\right\}.
~~~

For fixed $`P`$ and every fixed $`s>0`$, along all such primes $`p\to\infty`$, uniformly over their scalar roots,

~~~math
 \frac{\log N_{p,x}(p^{-s/d})}{\log p}
   \longrightarrow \max\!\left(0,1-\frac H{\log2}-\frac s2\right).
                                                               \tag{1}
~~~

Set $`s_*=2\max(0,1-H/\log2)`$. Above $`s_*`$ the count is exactly one eventually. At a positive $`s_*`$ the theorem gives $`p^{o(1)}`$ frequencies. There are infinitely many scalar reduction primes. Given any finite product $`Q`$ of primes, $`P(jQ)`$ is coprime to $`Q`$ because $`P(0)=\pm1`$, and its absolute value exceeds one for large $`j`$. No multiplicative-order or splitting condition beyond the scalar root is needed. For $`x\ne1`$ and $`n\ge2`$, equality of the sum modulus to $`n`$ forces equality of the first two phases and hence $`\xi=0`$. A root $`x=1`$ gives $`N=p`$. At $`x=-1`$ the squared normalized modulus is $`\cos^2(2\pi\xi/p)+\mathbf1_{n\text{ odd}}n^{-2}\sin^2(2\pi\xi/p)`$. Primes with either exceptional root divide the fixed nonzero integer $`P(1)P(-1)`$.

One finite observable suffices to recover the transition. Compute

~~~math
 a_{\min}(p,x)=1-\max_{\xi\ne0}
       \frac1n\left|\sum_{i\lt n}e(\xi x^i/p)\right|.
 \qquad
 \lim_{p\to\infty}\frac{-d\log a_{\min}(p,x)}{\log p}=s_* .
                                                               \tag{2}
~~~

For $`s<s_*`$ equation (1) gives nonzero frequencies, whereas for $`s>s_*`$ the last one has disappeared. This proves (2), including $`s_*=0`$ since $`a_{\min}\le1`$. Thus the limiting observable gives $`H=(1-s_*/2)\log2`$ when $`H<\log2`$.

## Real phases and the volume of an ellipsoid

For $`m=n`$ or $`n-1`$, put $`S_m(t)=\sum_{i<m}\sin^2(\pi t_i)`$ on the $`m`$-torus. Sampling $`t_i=\xi x^i/p`$ uniformly gives a law $`\nu_p`$. The event $`S_n\le an/2`$ implies the required modulus, by taking the real part. Conversely rotate all the phases $`z_i=e(t_i)`$ toward the direction $`\lambda`$ of their sum. The modulus condition gives $`\sum|z_i-\lambda|^2\le2an`$, so $`\sum_{i<n-1}|z_{i+1}-z_i|^2\le8an`$. Thus $`S_{n-1}\le2an`$ for the frequency $`(x-1)\xi`$, which is again uniform when $`x\ne1`$. These inclusions allow an arbitrary maximizing direction.

Let $`v_i`$ be the column of coefficients of $`X^i\bmod P`$ in the power basis. The native law $`\nu`$ samples $`t_i=v_i^{\mathsf T}t`$ modulo one with $`t`$ Haar on the $`d`$-torus. Set $`V=(v_0,\ldots,v_{m-1})`$ and $`G_m=VV^{\mathsf T}`$ for $`m\ge d`$. Write $`L=\sum_j|P_j|`$ and let $`\kappa_d`$ be the Euclidean unit ball volume. If $`0<R<1`$ and $`LR/2<1`$, then

~~~math
 \frac{\kappa_d(R/\pi)^d}{\sqrt{\det G_m}}
 \le\nu(\sqrt{S_m}\le R)
 \le\frac{\kappa_d(R/2)^d}{\sqrt{\det G_m}}.                         \tag{3}
~~~

Indeed the centered representatives $`y_i\in[-1/2,1/2)`$ satisfy $`\|y\|_2\le R/2`$ on this event, since $`|\sin\pi y|\ge2|y|`$. Each shifted recurrence $`\sum_jP_jy_{i+j}`$ is integral and has magnitude at most $`LR/2<1`$. Thus $`y=V^{\mathsf T}(y_0,\ldots,y_{d-1})`$ exactly. Conversely the real ellipsoid $`\|V^{\mathsf T}t\|_2\le R/\pi`$ embeds in the torus since the first $`d`$ columns are the identity. There $`|\sin\pi y|\le\pi|y|`$. This gives both volumes.

For $`\Delta_k`$ the Gram determinant of the first $`k`$ coefficient shifts of $`P`$, one has

~~~math
 \det G_m=\Delta_{m-d},\qquad
 (m-d)H\le\tfrac12\log\det G_m\le(m-1)H+\tfrac d2\log m.             \tag{4}
~~~

The shift columns span the orthogonal complement of the columns of $`V^{\mathsf T}`$. Their complementary maximal minors agree up to sign, with scale one from their respective triangular unit minors. Cauchy–Binet gives the identity. Multiplying $`V^{\mathsf T}`$ by the square Vandermonde matrix of the roots gives the columns of their first $`m`$ powers. Hadamard bounds each column norm by $`\sqrt m\max(1,|\alpha_j|)^{m-1}`$, and the squared Vandermonde determinant has magnitude $`|\mathop{\mathrm{disc}}P|\ge1`$. The lower bound follows by multiplying the successive Gram ratios, each at least $`M(P)^2`$ by the monic projection formula, Jensen and Parseval. [Gram bounds with normalization](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

## Transfer to the finite prime field

Suppose $`n-1\ge d`$, $`x\ne1`$ and $`L\sqrt{an}<1/2`$. Set

~~~math
 \eta=\sqrt a/(32\pi),\quad J=\lceil2/\eta\rceil,\quad
 k=\left\lceil\frac{4\log p+\log(nJ)}{\log4}\right\rceil,\quad
 B=k(J-1).
~~~

If $`(nB)^d\exp((n-1)H)<p`$, then

~~~math
 \frac{\kappa_d(\sqrt{an}/(2\pi))^d}{\sqrt{\det G_n}}-2p^{-4}
 \ \le\ \frac{N_{p,x}(a)}p\ \le \frac{\kappa_d(3\sqrt{an}/4)^d}{\sqrt{\det G_{n-1}}}+2p^{-4}.       \tag{5}
~~~

Convolve both $`m`$-coordinate laws with independent circle noises having density proportional to $`|J^{-1}\sum_{j<J}e(jt)|^{2k}`$. Its Fourier bandwidth is $`B`$. For an integer frequency vector in that box, let $`W`$ be its coefficient polynomial. Unless $`P\mid W`$, the nonzero resultant has magnitude at most $`(nB)^d\exp((n-1)H)<p`$, so $`W(x)\ne0\bmod p`$. Native and modular laws therefore have identical Fourier coefficients throughout the box and are exactly equal after convolution.

At circle distance greater than $`\eta`$ the absolute value before the $`2k`$ power is at most $`1/(2J\eta)\le1/4`$. At distance at most $`1/(2J)`$ it is at least $`2/\pi`$. Dividing by the integral shows that the probability of any bad coordinate is at most $`nJ(\pi/8)^{2k}\le p^{-4}`$. Otherwise $`\sqrt{S_m}`$ changes by at most $`u=\pi\eta\sqrt n=\sqrt{an}/32`$. Comparison through the common smoothed law sandwiches each modular ball of radius $`R`$ between the native ball masses of radii $`R-2u`$ and $`R+2u`$, with additive errors $`2p^{-4}`$. Apply (3) to $`R=\sqrt{an/2}`$ for the lower bound and $`R=\sqrt{2an}`$ for the upper bound. The radii after comparison are respectively at least $`\sqrt{an}/2`$ and at most $`3\sqrt{an}/2`$.

At $`a=p^{-s/d}`$ and fixed $`P`$, $`\log B=\tfrac{s}{2d}\log p+O_{P,s}(\log n)`$. The resultant condition holds eventually when $`H/\log2+s/2<1`$. In (5), (4) gives the logarithm of either main term as $`-nH-(s/2)\log p+O_{P,s}(\log n)`$. This proves (1) below the transition.

## Exclusion of every nonzero frequency above the transition

Suppose a nonzero frequency qualifies and $`L\sqrt{an}<1/2`$. Apply the adjacent-phase bound with $`m=n-1`$ and $`\xi'=(x-1)\xi\ne0`$. The centered real lifts obey the exact recurrence and $`|y_i|\le r=\sqrt{an/2}`$. There is a unique $`\beta\in\mathbb Q(\alpha)`$ with $`y_i=\mathop{\mathrm{Tr}}(\beta\alpha^i)`$ for $`i<d`$, by nondegeneracy of the trace and rationality of the lifts. The recurrence extends this through the window. The integers $`p\mathop{\mathrm{Tr}}(\beta\alpha^j)`$ are congruent to $`\xi'x^j`$ modulo $`p`$ for **all** $`j\ge0`$, by iterating the monic recurrence on the first $`d`$ entries.

The integral matrix with entries $`p\mathop{\mathrm{Tr}}(\beta\alpha^{i+j})`$, $`0\le i,j<d`$, has rank at most one modulo $`p`$. Its nonzero determinant is $`p^d\mathop{\mathrm{disc}}(P)\mathop{\mathrm{Norm}}(\beta)`$ by Vandermonde factorization. Smith normal form gives

~~~math
                |\mathop{\mathrm{disc}}(P)\mathop{\mathrm{Norm}}(\beta)|\ge1/p.
~~~

This argument also covers primes dividing the discriminant. For a conjugate $`z`$ of $`\alpha`$, the coefficients of $`P(T)/[(T-z)P'(z)]`$ are the row isolating its conjugate $`\beta_z`$ from the first $`d`$ traces and $`z^{m-d}\beta_z`$ from the last $`d`$. The coefficient length of $`P(T)/(T-z)`$ is at most $`dL/\max(1,|z|)`$ by synthetic division starting from the leading end for $`|z|\le1`$ and the constant end for $`|z|\ge1`$. Consequently

~~~math
 |\beta_z|\le\frac{rdL}{|P'(z)|}\max(1,|z|)^{-(m-d+1)} .
~~~

Multiplying and using $`\prod_z|P'(z)|=|\mathop{\mathrm{disc}}P|`$ yields the necessary finite inequality

~~~math
                  p\big(dL\sqrt{an/2}\big)^d\ge e^{(n-d)H}.             \tag{6}
~~~

At fixed $`P`$ this is impossible for large $`p`$ if $`1-s/2<H/\log2`$. Only the zero frequency then qualifies. At a positive transition point, monotonicity from below and $`N\ge1`$ give the remaining exponent in (1).

## A finite counting bound on both sides of the transition

Let $`\Gamma=\mathbb Z^d+p^{-1}(1,x,\ldots,x^{d-1})\mathbb Z`$, of covolume $`1/p`$, and $`E_m(R)=\{t:\|V^{\mathsf T}t\|_2\le R\}`$. Every nonzero $`\gamma\in\Gamma`$ satisfies

~~~math
 \|V^{\mathsf T}\gamma\|_2\ge\lambda_m
       :=\frac{e^{(m-d+1)H/d}}{dL p^{1/d}} .
~~~

Indeed the preceding trace determinant calculation applies directly to the real sequence $`V^{\mathsf T}\gamma`$ with $`r=\|V^{\mathsf T}\gamma\|_2`$. Its first $`d`$ entries are $`\gamma`$ and after multiplication by $`p`$ reduce to a scalar multiple of $`(1,x,\ldots,x^{d-1})`$, including the zero multiple. Integrality and the rank bound therefore hold for every lattice point. Packing disjoint ellipsoids of radius $`\lambda_m/2`$ gives $`\#(\Gamma\cap E_m(R))\le(1+2R/\lambda_m)^d`$. For the other direction, the mean point count in a translate of $`E_m(R/2)`$ is $`p\mathop{\mathrm{vol}}E_m(R/2)`$ by integration over a fundamental domain. Subtracting one point of a translate attaining at least the mean gives that many points in $`\Gamma\cap E_m(R)`$.

Assume $`n-1\ge d`$, $`x\ne1`$ and $`L\sqrt{an}<1/2`$. The lower ellipsoid $`E_n(\sqrt{an/2}/\pi)`$ embeds into the torus, where its distinct lattice points yield distinct qualifying frequencies. On the upper side the no-carry argument embeds the adjacent-phase event into $`E_{n-1}(\sqrt{an/2})`$. Thus the following comparison uses only the given prime:

~~~math
 \max\!\left(1,\frac{p\kappa_d}{\sqrt{\det G_n}}
             \left(\frac{\sqrt{an/2}}{2\pi}\right)^d\right)
 \le N_{p,x}(a)\le
       \left(1+\frac{\sqrt{2an}}{\lambda_{n-1}}\right)^d .
~~~

By (4) this yields $`\log N_{p,x}(a)=[\log p-nH+(d/2)\log a]_++O(d\log(2ndL))`$, with an absolute constant and $`[u]_+=\max(0,u)`$. For the last nonzero frequency choose $`R_0=3(\sqrt{\det G_n}/(p\kappa_d))^{1/d}`$. The translate bound puts more than one lattice point in $`E_n(R_0)`$. If $`R_0<1/2`$, distinct points give distinct residues and $`a_{\min}\le2\pi^2R_0^2/n`$. Together with (6), for fixed $`P`$ with $`H<\log2`$ this gives a one-prime estimate for all sufficiently large reducing primes:

~~~math
      H=\frac{\log p+(d/2)\log a_{\min}(p,x)}{n}
                     +O\!\left(\frac{d\log(2ndL)}{n}\right).
~~~

Indeed $`R_0\to0`$ exponentially by (4), so eventually $`L\sqrt{na_{\min}}<1/2`$ as required for (6). For the upper estimate on $`R_0`$, the inclusion of a cube of side $`2/\sqrt d`$ in the unit ball gives $`\kappa_d^{-2/d}\le d/4`$.

## The critical angular scale for varying sources

Let $`P,p,x`$ vary with $`H\to0`$. Assume only $`d\log(2n)=o(nH)`$. For each fixed $`\sigma>0`$, put $`a=\exp(-\sigma nH/d)`$. Then

~~~math
                  -\log\frac{N_{p,x}(a)}p
                        =(1+\sigma/2+o(1))nH.                          \tag{7}
~~~

A Gaussian upper estimate avoids any coefficient-length condition in (7). For $`s\ge e^{2H}`$ put $`\lambda=\pi^2/(4s)`$ and $`\Theta(b)=\sum_{j\in\mathbb Z}e^{-bj^2}`$. On $`|t|\le1/2`$, Poisson summation and pairing the opposite translated Gaussians give

~~~math
 e^{-s\sin^2(\pi t)}\le e^{-4st^2}\le
       \Theta(\lambda)^{-1}\sum_{j\in\mathbb Z}e^{-\lambda j^2}e(jt).
~~~

Indeed the paired terms give factors $`\cosh(2\pi^2jt/\lambda)\ge1`$ after extracting $`e^{-\pi^2t^2/\lambda}`$. Integration of the product of these nonnegative majorants over the native character torus leaves $`\Theta(\lambda)^{-m}`$ times the Gaussian sum over $`\{h\in\mathbb Z^m:Vh=0\}`$. Monic division shows that the $`m-d`$ coefficient shifts of $`P`$ give an integral basis of this lattice. Every Gram–Schmidt length is at least $`e^H`$ by the monic projection bound in (4). Sum the coefficient of the first basis vector with the later coefficients fixed, then continue in increasing Gram–Schmidt order. A translated one-dimensional Gaussian sum is largest at an integral center, giving the bound $`\Theta(\lambda e^{2H})^{m-d}`$. This gives

~~~math
 \log\nu(S_m\le R^2)
 \le sR^2-(m-d)H+\frac d2\log\frac{\pi}{4s}
                         +3m\exp(-4s e^{-2H}).
~~~

Here Markov's inequality supplies $`sR^2`$. Poisson summation gives $`\Theta(\lambda)\ge\sqrt{\pi/\lambda}`$ and $`\Theta(\lambda e^{2H})\le e^{-H}\sqrt{\pi/\lambda}\,(1+3e^{-4s e^{-2H}})`$ since $`4s e^{-2H}\ge4`$. [Gaussian domination on the power relation lattice](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

In this regime $`\log(1/a)/\log(2n)\to\infty`$. At either comparison radius $`R`$ of order $`\sqrt{an}`$, take $`s=1/(an)`$. The Gaussian upper bound has logarithm at most $`-nH+(d/2)\log a+O(d\log(2n))`$. The lower ellipsoid in (3) uses only $`R<1`$, independently of the coefficient length. Its logarithm is at least the same main term minus $`O(d\log(2n))`$ by (4) and $`|\log\kappa_d|=O(d\log(2d))`$.

The finite-field transfer uses the same noises as in (5). The logarithm of $`(nB)^d e^{(n-1)H}`$ is $`(1+\sigma/2+o(1))nH=o(\log p)`$, so the Fourier comparison is exact. Its proof through the common smoothed law requires no carry bound. The errors $`2p^{-4}`$ are negligible at this exponent. Also $`x\ne\pm1`$ eventually since $`0<|P(\pm1)|\le2^d e^H<p`$. This proves (7). Mignotte's bound $`\log L=O(\sqrt d\log(2d))`$ for irreducible polynomials with $`H\le1`$ can sharpen the explicit error in the separate lattice estimate and the condition for (6). [Mignotte's estimate quoted by Amoroso and Mignotte, page 2](https://www.impan.pl/shop/en/publication/transaction/download/product/83613#page=2)

For any sequence of units with $`H\to0`$, sufficiently large scalar reduction primes for its successive members satisfy the width condition of (7). The factor $`1+\sigma/2`$ consists of the measure term and the $`d`$ real phase coordinates of the shrinking ball. A positive lower bound for $`H`$ uniform in the source remains open.
