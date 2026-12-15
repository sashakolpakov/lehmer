# The fluctuations of the cusp orders for a cyclic binary word

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. At a uniform nonzero $`t\in\mathbb F_p`$ define

~~~math
 C(t)=\sum_{j=0}^{n-1}\left\|t x^j/p\right\|^2,\qquad
 \mu=\frac{n(p+1)}{12p},\qquad
 E(t)=\sum_{j=0}^{n-1}\cos(2\pi t x^j/p)+\frac n{p-1}.
~~~

Here $`\|z\|`$ denotes distance to the nearest integer and residue representatives may be chosen arbitrarily. Both $`C-\mu`$ and $`E`$ have mean zero. The variance $`\sigma^2`$ of $`C`$ is bounded above and below by absolute positive multiples of $`n`$ for sufficiently large $`p`$. Over **every** sequence of these primes and multipliers, $`(C-\mu)/\sigma`$ tends in distribution and in every fixed moment to a standard normal random variable. There is also an unconditional tail estimate with an absolute $`c>0`$,

~~~math
 \Pr\{|C-\mu|\ge z n\}
 \le 2\exp\!\left(-c z^2 n\left(\frac{\log\log n}{\log n}\right)^3\right)
 \qquad(0\le z\le1)
~~~

for sufficiently large $`p`$, after reducing $`c`$ if necessary. A Gaussian limit at the center allows frequencies at a distance proportional to $`n`$ to have a larger probability than $`e^{-cn}`$. The uniform bound of that latter strength remains open.

These are cusp orders of an explicit modular unit. For each direction $`a=x^j`$, use the Siegel-function ratio $`g_{(0,1/2+a/p)}/g_{(0,1/2)}`$. At a cusp represented by a matrix with bottom-left entry $`c`$ odd and $`c\equiv t\bmod p`$, its order in $`q=e^{2\pi iz}`$ after cusp transformation equals $`\tfrac12\|ta/p\|^2`$. Indeed $`B_2(\{1/2+y\})-B_2(1/2)=\|y\|^2`$ for the second Bernoulli polynomial. Thus $`C`$ is twice the order of the product in this normalization. Taking the $`24p`$-th power to obtain a modular function and passing to the local parameter of level $`2p`$ multiply the orders by fixed factors at that level. [Siegel-function product and cusp expansion](https://www.numdam.org/article/CM_1983__49_1_121_0.pdf#page=5)

## Comparing all moments by dilation

For every rearrangement-invariant Banach norm on real functions on the nonzero residues, one has

~~~math
 \frac{1+p^{-2}}{18}\|E\|
 \le \|C-\mu\| \le \frac{1-p^{-2}}6\|E\|.
~~~

This includes all $`L^s`$ norms for $`1\le s\le\infty`$ and the Luxemburg norm associated to $`v\mapsto e^{v^2}-1`$, with the same constants. To prove it, expand the continuous periodic function $`\|y\|^2`$ in its absolutely convergent Fourier series. Its constant term is $`1/12`$ and its $`r`$th cosine coefficient is $`(-1)^r/(\pi^2 r^2)`$ for $`r\ge1`$, by two integrations by parts on $`[-1/2,1/2]`$. Dilation by $`r`$ permutes the nonzero residues if $`p\nmid r`$. If $`p\mid r`$, the cosine at every site is constant in $`t`$. Centering therefore gives

~~~math
 \pi^2(C(t)-\mu)=\sum_{r\ge1,\ p\nmid r}\frac{(-1)^r}{r^2}\,E(rt).
~~~

The sum of the absolute coefficients is $`\zeta(2)(1-p^{-2})`$ before division by $`\pi^2`$. For the reverse bound change the sign and use the Dirichlet convolution inverse of $`k(r)=(-1)^{r+1}/r^2`$ restricted to integers coprime to $`p`$. At each odd prime $`\ell\ne p`$ the inverse local series is $`1-X/\ell^2`$. At two it is $`(1-X/4)/(1-X/2)`$, with sum of absolute coefficients $`3/2`$. Thus the sum of absolute coefficients in the inverse is

~~~math
 \frac32\prod_{\ell\text{ odd prime},\ \ell\ne p}(1+\ell^{-2})
 =\frac{18}{\pi^2(1+p^{-2})}.
~~~

Absolute convergence permits substitution of the dilation operators in the inverse series and multiplication of the two series. The triangle inequality proves both comparisons. For the forward direction at the variance level, the singular values below give the slightly smaller upper constant $`3(1-p^{-2})/20`$ after the multiplicative transform is normalized by $`\sqrt p`$.

## The variance

Let $`m(u)`$ count occurrences of a direction $`u`$ and let $`s(u)=(m(u)+m(-u))/2`$ on $`\mathbb F_p^\times`$. Put $`V=\sum_u s(u)^2-n^2/(p-1)`$. The centered variance satisfies

~~~math
 \frac{p}{p-1}\left(\frac{1+p^{-2}}{18}\right)^2 V
 \ \le\ \sigma^2\ \le
 \ \frac{p}{p-1}\left(\frac{3(1-p^{-2})}{20}\right)^2 V .
~~~

Indeed for a nontrivial even multiplicative character $`\chi`$ modulo $`p`$, the magnitude of the multiplier $`\sum_{u\ne0}\chi(u)\|u/p\|^2`$ divided by $`\sqrt p`$ is

~~~math
 \frac1{\pi^2}\left|\frac{1-\bar\chi(2)/2}{1-\bar\chi(2)/4}\right|
 \left|\prod_{\ell\text{ odd prime},\ \ell\ne p}
                     (1-\bar\chi(\ell)/\ell^2)^{-1}\right|.
~~~

This follows by summing the Fourier series against $`\chi`$. Evenness makes the two exponential terms in each cosine identical after summation, up to the common Gauss sum of modulus $`\sqrt p`$. The factor at two ranges from $`2/3`$ to $`6/5`$ in modulus. At every other prime use $`(1+\ell^{-2})^{-1}`$ and $`(1-\ell^{-2})^{-1}`$ as lower and upper bounds. Multiplying with $`\zeta(4)/\zeta(2)=\pi^2/15`$ gives the two displayed constants. Odd characters vanish by symmetry, and centering removes the trivial character. Multiplicative Parseval now yields the variance inequality. Since the original $`n`$ directions are distinct, $`\sum s(u)^2=(n+|\{x^j:j<n\}\cap\{-x^j:j<n\}|)/2`$, with the indices starting at zero. This proves $`\sigma^2\asymp n`$ at the stated prime width. [Gauss sums, Dirichlet series and generalized Bernoulli numbers](https://wstein.org/books/modform/modform/eisenstein.html)

## All-prime fluctuations

The existing exponential-sum estimate at logarithmic width gives $`\Pr(|E|\ge z n)\le C_1\exp(-c_1 z^2 n w_n)`$ on the nonzero residues, with $`w_n=(\log\log n/\log n)^3`$. Restricting a uniform frequency on all residues to a nonzero one changes probabilities by at most $`p/(p-1)`$, and the centering is $`n/(p-1)`$. Since $`|E|\le n+n/(p-1)`$, the same bound with absolute constants holds up to the end of the support. Tail integration bounds its Luxemburg norm for $`e^{v^2}-1`$ by $`C_2\sqrt{n/w_n}`$. The dilation comparison and Markov's inequality give the stated cusp tail. In particular the count with $`C(t)\le n/24`$ is $`O(p e^{-c n w_n})`$. [All-prime Fourier estimate and fixed moments](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md)

For the central limit first truncate the dilations to $`1\le r\le K`$ for a fixed $`K`$ and sufficiently large $`p`$. Denote the resulting centered sum for $`C-\mu`$ by $`C_K`$. In each fixed $`L^h`$ norm the discarded tail is $`O_h(\sqrt n/K)`$ by the triangle inequality, since the known fixed-moment estimate gives $`\|E\|_h=O_h(\sqrt n)`$ and all dilations retained in the tail preserve the law of $`E`$. In particular $`\sigma_K=\|C_K\|_2`$ satisfies $`|\sigma_K-\sigma|=O(\sqrt n/K)`$, so $`\sigma_K\gg\sqrt n`$ for all sufficiently large fixed $`K`$.

Here are details of the moment calculation for a fixed truncation. For fixed $`h,K`$, each nonempty minimal vanishing relation $`\sum_{i=1}^h c_i x^{j_i}=0`$ for specified nonzero integer weights $`|c_i|\le K`$ has $`O_{h,K}(n)`$ ordered exponent tuples $`0\le j_i<n`$. Minimal means that no nonempty proper subsum vanishes. This is the short-cell argument for signed relations with bounded integer weights inserted. After anchoring one site and dividing the window into intervals of length $`\lfloor c_{h,K}\log p\rfloor`$ there are boundedly many choices of intervals. In the polynomial matrix of relations the sum of absolute coefficients of a row is at most $`hK`$. Its minors have one-norm at most $`h!(hK)^h`$ and degree at most $`h\lfloor c_{h,K}\log p\rfloor`$. Taking $`c_{h,K}`$ sufficiently small leaves all determinant bounds in the common-factor argument below $`p`$ and gives the same lifting of one whole cell. In the lift the weights are absorbed into the fixed coefficients of the nondegenerate unit equation. The number of normalized exponent tuples per cell is bounded in terms of $`h,K`$, and translating the anchor back gives the factor $`n`$. [Common-factor and unit-equation proof for the cells](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases) · [Uniform bound for nondegenerate unit equations](https://arxiv.org/abs/math/0409604)

Expand each truncated cosine into two signed exponentials, and average first over all $`t`$ to use additive orthogonality. For every fixed choice of the harmonics and signs each contributing tuple splits into disjoint minimal vanishing blocks. No singleton block occurs. Each block costs $`O_{h,K}(n)`$ choices, so the contributions with a block of size at least three are $`O_{h,K}(n^{\lfloor(h-1)/2\rfloor})`$. For even $`h`$, the sum over all pairings, counted with multiplicity and the Fourier coefficients, equals $`(h-1)!!`$ times the variance of the uncentered cosine polynomial on all residues to the power $`h/2`$. Its mean there is zero. A tuple counted by two distinct pairings has at most $`h/2-1`$ connected components in the union of the pairings. Once one exponent in a component is chosen, each incident pair fixes the other power, hence at most one exponent in the window. The overcount is $`O_{h,K}(n^{h/2-1})`$. Passing to nonzero $`t`$ costs $`O_{h,K}(n^h/p)`$ in the raw moments, and centering there changes the normalized moments by $`o_{h,K}(1)`$. This proves the Gaussian moment limits for $`C_K/\sigma_K`$ for each sufficiently large fixed $`K`$.

For any fixed moment order, the $`L^h`$ error between the two variance-normalized variables is $`O_h(1/K)`$ using the tail estimate, the lower variance bound and $`\|C_K\|_h=O_h(\sqrt n)`$. Let $`p`$ tend to infinity at fixed $`K`$, then let $`K`$ tend to infinity. All moments converge to the corresponding Gaussian moments. The normal law is determined by its moments, giving the distributional convergence.
