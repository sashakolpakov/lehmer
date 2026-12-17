# The prime-cycle Laplacian from two theta values at one elliptic point

Let $`p`$ be an odd prime, $`x\in\mathbb F_p^\times`$ and $`a\ge2`$. Write $`e_p(t)=\exp(2\pi i t/p)`$. The ordered differences of $`1,x,\ldots,x^{a-1}`$ give a weighted Cayley graph of the additive group, with Laplacian eigenvalues

~~~math
 D_\xi=a^2-\left|\sum_{j=0}^{a-1}e_p(\xi x^j)\right|^2,\qquad \xi\in\mathbb F_p.
~~~

The near-maximal exponential-sum count is exactly $`N(p,x)=\#\{\xi:D_\xi\le2a-1\}`$. In the original problem $`a=\lfloor\log_2\lceil\log_2p\rceil\rfloor`$. The following estimates also hold for arbitrary lists of $`a`$ residues, including repeats. [The near-maximal sum and its order quantifiers](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md)

## A positive sum of dilated Laplacian eigenvalues

For $`0\le i\lt j\lt a`$ take $`z_{ij}=(x^i-x^j)/2`$ in $`\mathbb F_p`$. At $`\tau=i`$ give each odd integer $`v`$ weight $`e^{-2\pi v^2}`$. Make a second choice of weights by multiplying by the quadratic character $`\chi_8(v)=(-1)^{(v^2-1)/8}`$. For a choice $`\chi=1,\chi_8`$ define the normalized Fourier value

~~~math
 C_\chi(\xi)=\prod_{i\lt j}
 \frac{\sum_{v\ {\rm odd}}\chi(v)e^{-2\pi v^2}e_p(\xi z_{ij}v)}
      {\sum_{v\ {\rm odd}}\chi(v)e^{-2\pi v^2}} .
~~~

Both are Fourier transforms in the residue of a normalized coset-theta vector. The signs of $`\chi_8`$ depend only on the digit modulo eight, so both readings use the same point $`i`$ with one fixed auxiliary modulus. Set $`u=e^{-16\pi}`$. Their ratio is positive and

~~~math
 Z_\xi=\frac{1-u^2}{2u}\ln\frac{C_{\chi_8}(\xi)}{C_1(\xi)}
      =D_\xi+\sum_{m\ge3,\ m\ {\rm odd}}
       \frac{(1-u^2)u^{m-1}}{m(1-u^{2m})}D_{m\xi}.                       \tag{1}
~~~

In particular $`D_\xi\le Z_\xi\le(1+4e^{-32\pi})D_\xi`$ simultaneously at every frequency, independently of $`p,x,a`$.

To prove the identity, take $`\theta=2\pi\xi z_{ij}/p`$ using an integral representative of the residue. One has $`\cos\theta\ne0`$ since $`p`$ is odd. After cancelling the common weight at $`v=\pm1`$, the nome attached to $`h=(v^2-1)/8`$ is $`u`$. The character twist changes this nome to $`-u`$. At either real $`w=\pm u`$ the normalized one-digit factor has Jacobi product

~~~math
 \cos\theta\prod_{k\ge1}
 \frac{1+2w^k\cos(2\theta)+w^{2k}}{(1+w^k)^2}.
~~~

Both normalizing denominators are nonzero since the terms with $`v=\pm1`$ dominate the sum over $`|v|\ge3`$. All product factors beyond the cosine are positive. The formula at negative $`w`$ follows by analytic continuation of the normalized series in $`w`$ on the unit disk using the Jacobi product. Expanding the logarithms of the positive product gives the absolutely convergent series with terms $`2(-1)^{m+1}(\cos(2m\theta)-1)w^{km}/m`$. In the log ratio at $`-u,u`$ only odd $`k,m`$ remain. Summing over pairs uses $`4\sum_{i\lt j}\sin^2(m\theta_{ij})=D_{m\xi}`$. Summing over odd $`k`$ gives (1). [Jacobi's product for the second theta function](https://dlmf.nist.gov/20.5.E2) · [Coset-theta construction and normalization](../2026-12-16/the-exact-ordinary-binary-support-as-a-cusp-value.md#the-modular-function)

## Uniform inversion and the threshold count

Denote the sum over $`m\ge3`$ in (1) by $`(RD)_\xi`$. Its coefficient at odd $`m`$ is at most $`u^{m-1}/m`$, so $`\|R\|_{\infty\to\infty}\lt u^2`$. Also $`D_{m\xi}\le m^2D_\xi`$ by $`|\sin(mt)|\le m|\sin t|`$. Summing $`\sum_{m\ge3,\ m\ {\rm odd}}m u^{m-1}=u^2(3-u^2)/(1-u^2)^2<4u^2`$ proves the pointwise comparison. For $`k\ge1`$ the first $`k`$ terms of the inverse satisfy

~~~math
 D^{(k)}=\sum_{j=0}^{k-1}(-R)^j Z,\qquad
 |D^{(k)}_\xi-D_\xi|\le\min\{a^2u^{2k},(4u^2)^k D_\xi\}.               \tag{2}
~~~

Indeed $`D-D^{(k)}=(-R)^kD`$. Even truncations give lower bounds and odd truncations give upper bounds. The operator is a matrix of size $`p`$ after summing its absolutely convergent coefficients in each residue class modulo $`p`$.

For $`p>2a-1`$ there is an arithmetic bound for the number of ambiguous threshold decisions. Put $`T=2a-1`$. Then

~~~math
 \left|N(p,x)-\#\{\xi:D^{(k)}_\xi\le T\}\right|
       \le (p-1)\frac{\ln a}{16\pi k}.                                    \tag{3}
~~~

Each $`D_\xi-T`$ is an algebraic integer in the $`p`$th cyclotomic field. Reduction at $`1-\zeta_p`$ sends it to $`-T\ne0\bmod p`$. Thus the absolute norm of $`D_1-T`$ is at least one. Its factors are exactly $`D_\xi-T`$ for $`\xi\ne0`$, with multiplicity. Every absolute factor is at most $`a^2`$. If $`s`$ of these factors have modulus at most $`a^2u^{2k}`$, the norm is at most $`(a^2)^{p-1}u^{2ks}`$. Taking logarithms gives the right-hand side of (3). At frequency zero both measurements vanish. Any disagreement at another frequency satisfies the small-factor condition by (2).

Thus $`k\ge e^{ca}\ln(a)/(16\pi)`$ suffices for additive precision $`pe^{-ca}`$ in the actual count, for any chosen $`c>0`$. At the original width this number of terms is polynomial in $`\log p`$ for fixed $`c`$. The remaining uniform estimate is an upper bound of this order on the number of frequencies themselves. Formula (3) bounds the error made in measuring that number.

## Real Fourier moments of the ordinary binary word

For the original list $`1,x,\ldots,x^{n-1}`$, let $`F_\xi`$ be the absolute Fourier transform of its fair sign word, and $`G_\xi`$ that of the word obtained by using independent copies of any symmetric odd-integer digit $`V`$ with $`\mathbb EV^2=1+\delta<2`$. The sign word is a translated and dilated ordinary binary word, so averaging over frequencies gives exactly its absolute Fourier moments. For every real $`w>0`$ put $`E(F,w)=-\ln(p^{-1}\sum_\xi F_\xi^w)`$, and likewise for $`G`$. Then

~~~math
 F_\xi^{1+\delta}\le G_\xi\le F_\xi^{1-\delta},\qquad
 (1-\delta)E(F,w)\le E(G,w)\le(1+\delta)E(F,w).                           \tag{4}
~~~

For $`m=2h+1>0`$, the difference $`\cos(m\theta)-\cos\theta`$ is $`-2\sin(h\theta)\sin((h+1)\theta)`$. Among $`h,h+1`$ one is even. On that factor use $`|\sin(2j\theta)|\le j|\sin(2\theta)|`$ and on the other use $`|\sin(j\theta)|\le j|\sin\theta|`$. Averaging the resulting inequality with $`m=|V|`$ shows that $`\mathbb E\cos(V\theta)/\cos\theta`$ differs from one by at most $`\delta(1-t^2)/2`$, where $`t=|\cos\theta|>0`$. The lower bound on this ratio is at least $`t^\delta`$ by weighted arithmetic-geometric mean. The upper bound is at most $`t^{-\delta}`$ by $`1-t^2\le-2\ln t`$. Multiplication over the digits proves the pointwise estimate. Jensen applied separately to the powers $`1+\delta`$ and $`1-\delta`$ proves (4).

For the unfiltered positive theta weights at $`i`$ one has $`\delta=8u+O(u^2)`$ by the odd-digit series and $`u=e^{-16\pi}`$. In particular (4) at $`w=2`$ gives a lower bound $`\ln Y_n(x)\ge E(G,2)/(1+\delta)`$ by Parseval and Cauchy–Schwarz. A uniform positive lower bound on this measured entropy per digit would imply exponential growth of the original support.
