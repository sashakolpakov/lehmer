# Where the collision mass lies when the largest Fourier amplitudes disappear

Fix a nontorsion algebraic unit $\beta$ and a block length $m$ at which two different binary words agree. In the prime cyclic groups constructed below, the contribution to binary collisions from each fixed-width interval of log Fourier amplitudes around the collision-weighted mean has an explicit asymptotic order. The individual amplitudes in these intervals decay exponentially. Their number grows exponentially.

For $p$ prime put $n=\lceil\log_2p\rceil$. For a multiplier $x$ and additive frequency $h$, write
```math
       U_x(h)=\prod_{i=0}^{n-1}|\cos(\pi h x^i/p)|,\qquad L_h=-\log U_x(h).
```
All logarithms without a subscript are natural. These amplitudes are the singular values of the $n$-step binary affine walk. The corresponding eigenvalues of its positive operator are $U_x(h)^2$. The binary collision probability is $p^{-1}\sum_h U_x(h)^2$. [Walk and Fourier normalization](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md)

On a dyad $X<p\le2X$, choose a prime $\ell\sim(\log_2X)/m$. Consider reductions $x$ of $\gamma$ with $\gamma^\ell=\beta$. There are such $x$ of order exceeding $(\log_2p)^2$ at a positive proportion of primes in every sufficiently large dyad. The following conclusions hold at every reducing root after excluding $O_{\beta,m}(X^{1-c})$ primes for some $c>0$. They can therefore be imposed on the same primes as the bounds for large Fourier amplitudes at other powers of $x$. [Prime selection and powers of the multiplier](how-far-a-slow-binary-multiplier-can-hide-its-large-fourier-amplitudes.md)

## The annulus and its count

Use normalized Haar measure on the compact character group of the additive group $\mathbb Z[\beta]$. Write $\chi(\beta^i)=e^{2\pi i\theta_i}$. For each length $r$ define
```math
 z_r(s)=\int\prod_{i\lt r}|\cos(\pi\theta_i)|^s\,d\chi,\qquad
 \mu_r(s)=-(\log z_r)'(s),\qquad v_r(s)=(\log z_r)''(s).
```
These are finite-dimensional torus integrals. For positive real $s$, $\mu_r$ and $v_r$ are the mean and variance of the negative log amplitude under the law weighted by amplitude to the power $s$. Both are positive for $r\ge1$: the amplitude is continuous, equals one at the identity and takes distinct positive values on open sets. Put $`r_i=\#\{0\le j<n:j=i\bmod\ell\}`$, $0\le i<\ell$, and
```math
 Z_*(s)=\prod_{i<\ell}z_{r_i}(s),\qquad
 A_n(s)=\sum_{i<\ell}\mu_{r_i}(s),\qquad V_n(s)=\sum_{i<\ell}v_{r_i}(s).
```
All but $o(\ell)$ of the lengths are $m$, the other lengths differ by one. There is a closed real interval $I$ with $2$ in its interior on which the following bounds hold simultaneously. For every sufficiently large fixed $K$, uniformly for $s\in I$ and at every surviving root,
```math
 \#\{h:|L_h-A_n(s)|\le K\}
      \ \asymp_{\beta,m,K}
       \ \frac{p\,Z_*(s)\exp(s A_n(s))}{\sqrt n}.                         \tag{1}
```
Thus the ratio of the outer and inner radii in amplitude is the fixed number $e^{2K}$. The count per site has logarithmic limit
```math
       \log2+\frac{\log z_m(s)+s\mu_m(s)}{m}.
```
In particular the center at $s=2$ is at exponentially small amplitude. We retain the actual lengths $r_i$ in (1), because replacing $A_n$ by $\ell\mu_m$ can move the center by more than its standard deviation.

Under the probability on frequencies proportional to $U_x(h)^2$, the variable $(L_h-A_n(2))/\sqrt{V_n(2)}$ converges to a standard normal, with distribution-function error $O_{\beta,m}(n^{-1/2})$. Thus any fixed interval in these standardized coordinates carries its Gaussian share of the total collision mass. An interval of fixed width in $L_h$ centered at $A_n(2)$, as in (1), carries order $1/\sqrt n$ of that mass.

## Comparing complex moments at the actual prime

For a nonzero word difference to collide after reduction, its norm must be divisible by the prime. This observation also gives error control for complex Fourier weights. Set
```math
 f_s(u)=|\cos\pi u|^s,\qquad
 a_k(s)=\int_0^1 f_s(u)e^{-2\pi iku}\,du,\qquad
 Z_{p,x}(s)=p^{-1}\sum_{h\bmod p} U_x(h)^s .
```
On a closed complex disk centered at $2$ with $\Re s>1$, two integrations by parts give $|a_k(s)|\le C/(1+k^2)$ uniformly. At a zero of the cosine the first derivative tends to zero and the second derivative is integrable, uniformly on smaller closed disks. The $a_k$ are analytic there. For a disk of radius $\rho$, put $b_k=\sup_{|s-2|\le\rho}|a_k(s)|$ and $B=\sum_k b_k$. Dominated convergence gives $B\to1$ as $\rho\to0$, because the Fourier coefficients of $\cos^2(\pi u)$ are $1/2,1/4,1/4$ at $0,\pm1$. Also $\sum_k b_k\log(2+|k|)<\infty$.

Write $W(T)=\sum_{j<n}k_jT^j$ for an integer vector of Fourier indices. In the product Fourier expansion the coefficient is $\prod_j a_{k_j}(s)$. Character orthogonality keeps precisely the words with $W(x)=0\bmod p$. In characteristic zero it keeps precisely $W(\gamma)=0$. Since $\mathbb Q(\gamma)$ has degree $\ell$ over $\mathbb Q(\beta)$, this last condition is equivalent to vanishing separately in every residue class of positions modulo $\ell$. The native Fourier sum is therefore $`Z_*(s)`$, even for complex $s$. The degree assertion and transfer of ordinary support use the same power basis. [Radical degree and finite-block counts](which-finite-block-collision-rates-occur-in-high-order-prime-fields.md#the-finite-block-pressure-in-a-full-degree-radical)

Each $W(\gamma)\ne0$ is an algebraic integer. Its norm satisfies
```math
 \log|N(W(\gamma))|\le [\mathbb Q(\gamma):\mathbb Q]\,
          \log\left(1+\sum_{j\lt n}|k_j|\right)+(n-1)\log M(\beta).
```
Here $\log M(\gamma)=\log M(\beta)$ and the degree is $O_{\beta,m}(n)$. Divide by $\log X$ to bound the number of dyadic prime divisors. If a collision occurs at **any** root above $p$, that prime divides this same integer. Taking absolute values before summing over primes and using $\log(1+\sum |k_j|)\le\sum_j\log(1+|k_j|)$ gives, at either possible width in the dyad,
```math
 \sum_{X\lt p\le2X}\ \sup_{x,\ |s-2|\le\rho}
             |Z_{p,x}(s)-Z_*(s)| \ \le\ C_{\beta,m,\rho}\, n B^n.       \tag{2}
```
The supremum runs over the reducing roots, with value zero at primes without a root. Absolute convergence justifies exchanging the countable sum of indices with the prime sum.

By the assumed collision, $z_m(2)>2^{-m}$. Indeed it is the probability that two independent fair binary blocks agree at $\beta$, and a collision adds a pair to the diagonal. Shrink the disk so that all $z_{m}, z_{m-1}, z_{m+1}$ are nonzero and
```math
       \log B-\frac1m\log\inf_{|s-2|\le\rho}|z_m(s)|<\log2.
```
Since $\log X=n\log2+O(1)$, (2) and this strict inequality give, outside $O(X^{1-c})$ dyadic primes, uniformly over the entire disk and every reducing root,
```math
                  Z_{p,x}(s)= Z_*(s)\big(1+O(e^{-cn})\big)              \tag{3}
```
after decreasing $c>0$. For example, use the lower bound for $`|Z_*|`$ coming from the displayed infimum and the $o(\ell)$ exceptional lengths, and apply Markov's inequality to (2). The contribution of $h=0$ is included throughout.

## From moments to an interval of fixed width

Fix a smaller real interval $I$ around two. Since $m$ is fixed, $V_n(s)\asymp n$ uniformly on $I$. The disk comparison allows a common analytic logarithm of the relative error in (3); its first derivative is also $O(e^{-cn})$ on a smaller disk by Cauchy's estimate. Give $h$ probability $U_x(h)^s/(pZ_{p,x}(s))$. The characteristic function of $(L_h-A_n(s))/\sqrt{V_n(s)}$ is
```math
 \exp[-iu A_n(s)/\sqrt{V_n(s)}]\,
       \frac{Z_{p,x}(s-iu/\sqrt{V_n(s)})}{Z_{p,x}(s)} .
```
Replacing the moments here by $`Z_*`$ has relative error $O(e^{-cn}|u|/\sqrt n)$ for $|u|\le c_1\sqrt n$. For the resulting product, each $\log z_r$ has uniformly bounded third derivative near $I$. Taylor expansion of its log characteristic function, summed over the blocks, gives $-u^2/2+O(|u|^3/\sqrt n)$. Choosing $c_1>0$ small, the difference from $e^{-u^2/2}$ is bounded by $C |u|^3 e^{-c_2u^2}/\sqrt n$ on this range. Esseen's smoothing inequality with cutoff $c_1\sqrt n$ gives a distribution-function error of order $n^{-1/2}$. [Esseen's smoothing inequality, Appendix A.6](https://www.weizmann.ac.il/math/sarigo/sites/math.sarigo/files/uploads/transferoperatorcourse-bonn.pdf#page=45)

For fixed $K$ large enough, the standard Gaussian probability of $[-K/\sqrt{V_n},K/\sqrt{V_n}]$ exceeds twice the endpoint errors with a positive margin of order $n^{-1/2}$. The weighted probability of $|L_h-A_n|\le K$ is consequently bounded above and below by positive multiples of $n^{-1/2}$. On this event $U_x(h)^{-s}$ lies between $e^{s(A_n-K)}$ and $e^{s(A_n+K)}$. Removing the weight and using (3) proves (1).

## A four-position example with an explicit exponent

Let $\beta$ be the real root of $T^3-T-1$ and take $m=4$. There are $14$ distinct binary sums in one block. Its Haar phases have the form $(u,v,w,u+v)$, with $u,v,w$ independent and uniform modulo one. Thus $z_4(s)=a_0(s)\sum_{k\in\mathbb Z}a_k(s)^3$. The beta integral and $\cos(2\pi u)=2\cos^2(\pi u)-1$ give
```math
 a_0(s)=\frac{\Gamma((s+1)/2)}{\sqrt{\pi}\Gamma(1+s/2)},\qquad
 a_1(s)/a_0(s)=s/(s+2).
```
Every $a_k(2)$ for $|k|\ge2$ vanishes. Uniform Cauchy bounds control their cubes by $O(|s-2|^3/(1+k^2)^3)$. Hence $\log z_4(s)=4\log a_0(s)+\log(1+2(s/(s+2))^3)+O(|s-2|^3)$. This gives the exact constants
```math
 z_4(2)=5/64,\qquad \mu_4(2)=4\log2-43/20,\qquad
 v_4(2)=\pi^2/3-3-9/400 .
```
The collision annulus has amplitudes $p^{-0.2245514\ldots+o(1)}$ and contains $p^{0.5295849\ldots+o(1)}$ frequencies. Its total squared amplitude has exponent $0.0804820\ldots$ in base $p$ and is of order the full collision mass divided by $\sqrt n$. This four-position example has ordinary support $p^{0.9518387\ldots+o(1)}$. The same annulus theorem applies to the degree-ten Salem example of ordinary support below $p^{1/4}$ and to the hypothetical arbitrarily slow examples, with their own block integrals. It gives the location and size of the contributing frequencies on these prime families. A uniform lower bound for ordinary support over all eligible multipliers remains open.

The count at an exponent and a shrinking width fixed in advance gives a stronger equivalent criterion for the conjecture. [Single-annulus criterion and proof](a-single-shrinking-annulus-for-the-binary-sum-problem-in-a-prime-field.md)
