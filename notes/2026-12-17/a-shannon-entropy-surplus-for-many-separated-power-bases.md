# A Shannon entropy surplus for many separated power bases

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$. Select $`L`$ disjoint intervals of $`d`$ consecutive powers with arbitrary starting positions. Write $`H_L`$ for the Shannon entropy in nats of the sum from these positions with independent fair binary digits. There is an absolute error $`o_L(1)`$ tending to zero as $`L\to\infty`$ such that

~~~math
 \frac{H_L}{d}\ \ge\ \frac12\ln(\pi e L/2)
             +\frac{\ln(3/2)-1/3}{192}-o_L(1).
 \tag{1}
~~~

The entropy of repeating the same integral basis $`L`$ times, divided by $`d`$, is $`H(\mathrm{Bin}(L,1/2))=\tfrac12\ln(\pi e L/2)+o_L(1)`$. The positive surplus in (1) holds uniformly in the degree and all spacings. Earlier results gave the leading Shannon term for arbitrary independent bases and a degree-sized surplus in collision entropy for power bases. Consecutive dense intervals also admit stronger asymptotic estimates from grids of prime directions. [Entropy power estimate for arbitrary bases](../../research/lehmer-mahler-measure/entropy-power-growth-from-independent-binary-bases.md) · [Collision entropy of separated power bases](../2026-12-09/the-fair-collision-cost-of-many-nonrepeating-power-bases.md) · [Prime-direction estimate for dense sites](../2026-12-09/fair-binary-growth-from-several-prime-directions-at-common-precision.md)

## Adding many independent copies of one pair of bases

Choose two of the intervals. In coordinates of the earlier basis the second is represented by the unimodular integer matrix $`T`$ for multiplication by $`\alpha^h`$, for some $`h\ge d`$. There are $`t>d/48`$ rows on which two disjoint $`t`$-column minors of $`T`$ are nonsingular. This follows from the rational monomial rank-distance bound $`d/8`$ and the two-minor bound at one sixth that distance. Let $`X,Y`$ have all coordinates independent with distribution $`\mathrm{Bin}(m,1/2)`$, the two vectors being independent. Set $`P=X+TY`$, $`M=X-TY`$ and $`R=P\bmod2=M\bmod2`$. With $`b_m=H(\mathrm{Bin}(m,1/2))`$, bit complementation, uniformity of $`R`$ and reconstruction from $`(P,M)`$ give

~~~math
 H(P)=d b_m+\tfrac d2\ln 2+\tfrac12 I(P;M\mid R).
~~~

This identity extends the two-block Shannon calculation to $`m`$ independent copies of each input. [Two-block identity and minor hypotheses](a-surplus-over-the-two-basis-bounds-for-ordinary-binary-powers.md)

Restrict the statistic $`P+M-m\boldsymbol 1`$ to the $`t`$ common rows and call the restricted vector $`S`$. Under the true joint law $`S`$ is the restriction of $`2X-m\boldsymbol 1`$, so $`\mathbb E\|S\|^2=mt`$. Under the product of the two conditional marginals, subsequently averaged over $`R`$, write $`S=S_0+E`$ with $`\|E\|^2\le t`$. To see this take a uniform $`R`$, independent $`Y,Y'`$ with the original laws, and independent vectors $`X_0,X'_0`$ of $`\mathrm{Bin}(m-1,1/2)`$ coordinates. Add one bit in each coordinate of $`X_0`$ to obtain the prescribed parity $`R-TY`$ and one in each coordinate of $`X'_0`$ for $`R+TY'`$. These forced bits give precisely the respective conditional laws, since an additional independent fair bit would make each parity uniform regardless of $`X_0,Y`$. Now $`S_0`$ is the restriction of $`X_0+X'_0-(m-1)\boldsymbol1+T(Y-Y')`$. The error is the sum of the two forced bit vectors minus $`\boldsymbol1`$.

For each fixed $`a>0`$, uniformly in $`t`$ and $`T`$, the averaged product law satisfies

~~~math
 \mathbb E_{\rm prod}\exp[-a\|S\|^2/(2m)]
     \ \le\ \left[(1+3a/2)^{-1/2}+o_m(1)\right]^t .
 \tag{2}
~~~

First use $`\|S\|^2\ge(1-\delta)\|S_0\|^2-t/\delta`$ with $`\delta=m^{-1/2}`$. This gives a multiplicative cost $`e^{a/(2\sqrt m)}`$ per row and replaces the parameter by $`a'=a(1-\delta)`$. The coordinates of the first summand of $`S_0`$ have characteristic function $`\cos^{2m-2}(\pi y)`$, and each digit difference in $`Y-Y'`$ has characteristic function $`\cos^{2m}(\pi y)`$. All are nonnegative. Fourier inversion on the torus for the Gaussian test $`g(k)=e^{-a'k^2/(2m)}`$ lets us discard the factors outside the two chosen minors. Bound the remaining digit factors by $`f_m(y)=\cos^{2m-2}(\pi y)`$. One product of these factors is in the coordinate directions and two more are pulled back by the transposes of the selected minors. The Fourier transform of the test is nonnegative. Hölder with exponents $`p_0=1+3a'/2`$ and $`p_1=3+2/a'`$ on each of the three products bounds the integral by

~~~math
                        [\|\widehat g\|_{p_0}\,\|f_m\|_{p_1}^3]^t .
~~~

The norms use Haar probability on the circle. The integer minor transposes preserve Haar measure on the $`t`$-torus by surjectivity.

For the one-variable limit use $`w=2\pi\sqrt m\,y`$ on $`-1/2\le y\le1/2`$. Poisson summation gives $`\widehat g(y)=\sqrt{2\pi m/a'}\sum_{j\in\mathbb Z}e^{-2\pi^2m(y-j)^2/a'}`$. The rescaled Gaussian factor tends to $`e^{-w^2/(2a)}`$ after removing its prefactor, and $`f_m`$ tends to $`e^{-w^2/4}`$. The shifted Gaussian tails and the bound $`|\cos(\pi y)|\le e^{-\pi^2y^2/2}`$ dominate the rescaled integrals by Gaussians. In all four norm integrals the limiting exponent of $`-w^2/2`$ is $`1/a+3/2`$, since $`p_0/a'=p_1/2`$. The norm factors together have one power of the integration measure since $`1/p_0+3/p_1=1`$. Thus the limiting product is

~~~math
       \frac{\sqrt{2\pi/a}}{2\pi}
       \int_{\mathbb R}e^{-(1/a+3/2)w^2/2}\,dw=(1+3a/2)^{-1/2},
~~~

proving (2).

Apply the variational bound for relative entropy to the joint and product laws at each residue using the test $`-a\|S\|^2/(2m)`$. Jensen's inequality allows the product expectations to be averaged before taking the negative logarithm. Inserting (2) gives

~~~math
 I(P;M\mid R)\ \ge\ \frac t2[\ln(1+3a/2)-a-o_m(1)].
~~~

At $`a=1/3`$ the bracket tends to $`\ln(3/2)-1/3>0`$. Using $`b_m=\frac12\ln(\pi e m/2)+o_m(1)`$ and $`t>d/48`$ in the entropy identity yields, for $`\gamma=(\ln(3/2)-1/3)/192`$,

~~~math
             H(X+TY)/d\ \ge\ \tfrac12\ln(\pi e m)+\gamma-o_m(1).
             \tag{3}
~~~

All one-variable errors are independent of the pair of bases.

## The entropy power increment for a new pair

Put the $`L`$ bases in disjoint pairs, dropping one basis temporarily if $`L`$ is odd. Let $`Z`$ be the sum from previously taken pairs and $`W`$ the independent fair sum from the next two bases. Work in the coordinates of the first basis of this new pair, which contain every earlier endpoint in $`\mathbb Z^d`$. Let $`Y_j`$ be the sum of $`j`$ independent copies of $`W`$, independent of $`Z`$. For every $`m\ge1`$,

~~~math
 m[H(Z+W)-H(Z)]\ \ge\ H(Z+Y_m)-H(Z)
       \ \ge\ \tfrac d2\ln\left(1+
                         e^{2(H(Y_{m-1})-H(Z))/d}\right).
 \tag{4}
~~~

The successive increments on adding copies of $`W`$ decrease by data processing for the mutual information of the newest copy with the running total. For the second inequality add independent continuous uniforms $`D,D'`$ on the unit cube to $`Z`$ and $`Y_{m-1}`$. Their differential entropies are the respective discrete entropies. The continuous entropy power inequality gives the displayed lower bound on the differential entropy gain of their sum. Its fractional part is uniform. Its integer part has the law of $`Z+Y_{m-1}`$ plus an independent fair binary cube in the first basis, since each coordinate of $`D+D'`$ has a fair carry and different coordinates are independent. Thus its differential entropy is at most the Shannon entropy of that integer part, by conditioning on the fractional part. Adding an independent fair cube in the second basis completes $`Y_m`$ and can only increase the entropy. This proves (4). [Proof of the single-basis smoothing inequality and binomial asymptotic](../../research/lehmer-mahler-measure/entropy-power-growth-from-independent-binary-bases.md#one-block-and-a-choice-of-smoothing-length)

Write $`z=\exp(2H(Z)/d)`$. After the new pair (4) bounds the next entropy power below by $`z(1+e^{2H(Y_{m-1})/d}/z)^{1/m}`$. Taking $`m=1`$ already increases $`z`$ by at least one, so $`z`$ grows at least linearly with the number of steps. For $`m=\lceil\sqrt z\rceil`$ and $`z\to\infty`$, (3) implies $`e^{2H(Y_{m-1})/d}\ge \pi e m\exp(2\gamma-o_m(1))`$. Substitute this lower bound inside the increasing function. Using $`\ln(1+u)=u+O(u^2)`$ for $`u=O(m/z)`$ and $`e^v\ge1+v`$, the entropy power gain per pair is at least $`\pi e\exp(2\gamma)-o_z(1)`$, uniformly in all pairs and $`d`$. Summing over $`\lfloor L/2\rfloor`$ pairs gives a lower bound of $`(\pi e\exp(2\gamma)-o_L(1)) L/2`$. Restoring any dropped independent basis only increases entropy. Taking the logarithm proves (1).

At every prime where the binary equality partition on the selected sites is preserved, the law has the same list of atom masses, so (1) transfers verbatim. For example, shift the first selected exponent to zero, let $`N-1`$ be the largest shifted exponent, and take a scalar reduction of $`\alpha`$ at a prime $`p>(Ld)^d M(\alpha)^{N-1}`$. The norm of each nonzero difference of selected binary words is at most this bound, so no new equality can occur. At unbounded $`L`$ the growth in (1) is logarithmic per degree, leaving a uniform positive exponential rate per site open.
