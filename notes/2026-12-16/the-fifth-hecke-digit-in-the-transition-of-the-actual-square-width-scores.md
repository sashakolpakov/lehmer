# The fifth Hecke digit in the transition of the actual square-width scores

Fix $`0<\lambda<\log2`$. Let $`G_k=\min_P2^{\deg P}\|P^{[k]}\|_1`$ over minimal polynomials of nontorsion algebraic units, keeping multiplicities when the roots are powered. Take $`c_n=\mathbf1_{31\nmid n}\mathbf1_{G_{n^2}\ge e^{\lambda n^2}}`$ and $`a_n=\sum_{t\mid n}tc_t`$. If there is a first missing eligible index $`M`$, let $`P`$ be any polynomial attaining $`G_{M^2}`$, and put $`d=\deg P`$. With absolute implied constants,

~~~math
 \#\{n\ge M:c_n=1\}
 \ll M\,\frac{(\log(2d))^{1/18}}{d^{1/36}}.                         \tag{1}
~~~

The same bound controls the number of exceptions to the following exact Hecke coefficient profile over **all** $`1\le n<\sqrt2 M`$ coprime to $`2\cdot3\cdot5\cdot7\cdot31`$:

~~~math
             6a_n-a_{5n}=5n\,\mathbf1_{\{M/5\le n\lt M\}}.              \tag{2}
~~~

In particular the Eisenstein congruence modulo $`25`$ holds throughout the outer interval $`[M,\sqrt2M)`$ except on the set bounded in (1). If $`\lambda\downarrow0`$ along thresholds with omissions, the winning degrees tend to infinity by finiteness in bounded degree and measure. The exceptional proportion then tends to zero. This estimate uses the polynomial that attains the minimum. The support and cutoff conditions alone permit every eligible index in $`(M,\sqrt2 M)`$ to survive. The existing dyadic criterion asks for a lift at unboundedly many indices $`n=2^j`$ at a single fixed threshold. Formula (2) does not establish that criterion. [Dyadic test modulo 25](one-more-hecke-digit-at-five-on-the-dyadic-coefficients.md) · [Qualitative moving-window theorem for polynomial schedules](where-the-odd-index-score-selector-ends-in-a-moving-window.md#a-uniform-estimate-for-an-individual-polynomial)

## A uniform finite estimate on square windows

Write $`H=\log M(P)`$ and $`E_k=\log\|P^{[k]}\|_1-kH`$. At (1)'s winner $`0<H<\lambda`$. For any such polynomial with $`d\ge2`$ and $`H\le\log2`$, and **any interval** of $`W\ge2`$ consecutive positive integers, one has

~~~math
 0\le\frac1{Wd}\sum_{m\in I}E_{m^2}
 \ll \left(\frac{\log(2d)}{\sqrt d}\right)^{1/9}+W^{-1/5}.           \tag{3}
~~~

For a proof write the conjugates as $`\alpha_i=|\alpha_i|e(\theta_i)`$, $`e(x)=e^{2\pi i x}`$, and put $`w_i=\min(|\alpha_i|,|\alpha_i|^{-1})e(\theta_i)`$. Let $`\Delta`$ be the normalized discrepancy of the angles on arcs of $`\mathbb R/\mathbb Z`$. The nonzero integral discriminant gives, at $`r=e^{-1/d}`$,

~~~math
 \sum_{s\ge1}\frac{r^s}{s}\left|\sum_i w_i^s\right|^2
       \le d\bigl(2H+1+\log(2d)\bigr).
~~~

Indeed $`|\alpha_i-\alpha_j|\le\max(1,|\alpha_i|)\max(1,|\alpha_j|)|1-\bar w_iw_j|`$. Apply $`|1-z|\le 2|1-rz|/(1+r)`$ for $`|z|\le1`$ to the ordered distinct pairs. The resulting total smoothing cost is at most $`d`$ and restoring the diagonal costs at most $`d\log(2d)`$. Expanding the smoothed logarithm proves the bound. Also $`|\sum_i(e(s\theta_i)-w_i^s)|\le 2sH`$, since $`\sum_i|\log|\alpha_i||=2H`$. In the Erdős–Turán discrepancy inequality truncate at $`K=\lfloor\sqrt d\rfloor`$. Cauchy–Schwarz and $`r^{-K}\le e`$ give

~~~math
 \Delta\ll K^{-1}+\sqrt{(2H+1+\log(2d))\log(2K)/d}+KH/d
       \ll \log(2d)/\sqrt d .
~~~

[Erdős–Turán inequality, Theorem 2.3](https://arxiv.org/pdf/1509.01752#page=5) · [Discriminant estimate for reflected conjugates](where-the-odd-index-score-selector-ends-in-a-moving-window.md#a-finite-gcd-bound-and-relative-accuracy-near-the-square-root-of-the-degree)

Set $`b_k(m)=d^{-1}\sum_i w_i^{km^2}`$. We claim

~~~math
 \frac1W\sum_{m\in I}|b_k(m)|
 \ll (k\Delta)^{1/8}+\left(\frac{\log(2W)}W\right)^{1/4}
 \qquad(k\ge1).                                                     \tag{4}
~~~

Expand the mean square over ordered pairs $`i,j`$. For each pair the weight $`|w_i w_j|^{km^2}`$ decreases in $`m`$ and is at most one. By summation by parts its weighted exponential sum is bounded by the largest absolute partial sum of the phases. For $`t=k(\theta_i-\theta_j)`$ and $`1\le J\le W`$, van der Corput's inequality bounds the square of every such partial sum, divided by $`W^2`$, by

~~~math
 C\left(\frac1J+\frac1J\sum_{h=1}^J
      \min\left(1,\frac{1}{W\|2ht\|_{\mathbb R/\mathbb Z}}\right)\right).
~~~

Here zero distance contributes one. Applying the inequality to the partial interval padded by zeros within the $`W`$ positions gives this estimate even for prefixes shorter than $`J`$. Its shifted correlations are geometric sums with frequency $`2ht`$. For fixed $`j`$, the fraction of $`i`$ with $`\|2hk(\theta_i-\theta_j)\|\le v`$ for $`0\le v\le1/2`$ is at most $`2v+O(hk\Delta)`$, by taking the preimages of an arc. Integrating the level sets of the truncated reciprocal shows that its mean over pairs is $`O(\log(2W)/W+hk\Delta)`$. Jensen's inequality now bounds the mean square of $`b_k`$ by $`C(J^{-1}+\log(2W)/W+kJ\Delta)^{1/2}`$. Taking a further square root and choosing $`J`$ within a constant factor of $`\min(W,(k\Delta)^{-1/2})`$ proves (4) when $`k\Delta\le1`$. When $`k\Delta>1`$, the bound follows from $`|b_k|\le1`$. [Van der Corput differencing](https://websites.umich.edu/~hlm/math775/ch17.pdf#page=9)

For $`0<u<1`$, the same circle smoothing, followed by Parseval and Cauchy–Schwarz on the polynomial coefficients, gives

~~~math
 \frac{E_{m^2}}d\le\frac{\log(d+1)}{2d}+
 \log\frac{2}{1+u}+\sum_{k\ge1}\frac{u^k}{k}|b_k(m)|.
~~~

Nonnegativity follows from the circle formula for Mahler measure. Set $`1-u=\max(\Delta^{1/9},W^{-1/5})`$ when this is below $`1/2`$; otherwise the bound $`E_{m^2}\le d\log2`$ suffices. Use (4), $`\sum_{k\ge1}u^k k^{-7/8}\ll(1-u)^{-1/8}`$, and $`\sum_{k\ge1}u^k/k=\log(1/(1-u))`$. The contribution $`O((\log(2W)/W)^{1/4}\log(2W))`$ is $`O(W^{-1/5})`$. This proves (3).

## How the first winner bounds all later passes

At the first omission the score bounds imply $`(\lambda-H)M^2>d\log2`$, and hence $`d<M^2`$. At a pass $`n\ge M`$ the score of this same polynomial must be at least $`e^{\lambda n^2}`$. Therefore

~~~math
   E_{n^2}/d\ge (\lambda-H)n^2/d-\log2
              > \bigl((n/M)^2-1\bigr)\log2.
~~~

Since $`E_{n^2}/d\le\log2`$, every pass has $`n<\sqrt2 M`$. Applying (3) throughout $`[M,2M)`$ and using $`M>\sqrt d`$ shows that its mean normalized excess is $`O(\eta)`$, where $`\eta=(\log(2d)/\sqrt d)^{1/9}`$. For any $`0<v\le1`$, at most $`vM+1`$ indices lie below $`(1+v)M`$ in this window. Above that point Markov's inequality bounds the number of passes by $`O(M\eta/v)`$. Take $`v=\sqrt\eta`$ when $`\eta<1`$, and use the cutoff bound in the remaining bounded degrees. This proves (1).

Finally, for the coprime indices in (2), the divisors give $`6a_n-a_{5n}=5\sum_{t\mid n}t(c_t-c_{5t})`$. Each proper divisor is at most $`n/11`$, so both it and its fivefold multiple are eligible and below $`M`$. Thus the sum is $`5n(c_n-c_{5n})`$. The true selector differs from $`\mathbf1_{31\nmid t}\mathbf1_{t<M}`$ at only the indices bounded by (1). Each such index can affect at most two tested $`n`$, proving (2).
