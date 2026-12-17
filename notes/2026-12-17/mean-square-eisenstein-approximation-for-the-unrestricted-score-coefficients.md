# Mean-square Eisenstein approximation for the unrestricted score coefficients

For the minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[m]}`$ raise all roots to the $`m`$th power with multiplicity. Put $`g_m=\min_P\log(2^{\deg P}\|P^{[m]}\|_1)`$, using the sum of absolute coefficients. Its doubling defect $`u_m=2g_m-g_{2m}`$ gives a Lambert series with coefficients

~~~math
 F(q)=\sum_{m\ge1}u_m\frac{q^m}{1-q^{2m}},\qquad
 b_{2^v w}=[q^{2^v w}]F=\sum_{d\mid w}u_{2^v d},\qquad
 c_{2^v w}=\tau(w)\quad(w\text{ odd}).
~~~

Here $`\tau(w)`$ counts divisors. The numbers $`c_n`$ are the positive Fourier coefficients of a weight-zero, level-two Eisenstein eigenfunction at spectral parameter $`1/2`$, in the Bessel basis. A superscript $`0`$ denotes scores from the fixed degree-ten Lehmer polynomial alone. Its torus mean $`C_0`$ satisfies $`11\log 2\le C_0<16\log 2`$. A drop means that some unit has smaller Mahler measure than this benchmark. [Eisenstein eigenfunction and benchmark mean](the-benchmark-score-on-the-divisors-of-almost-every-odd-integer.md#the-eisenstein-series-giving-the-normalization)

**Theorem.** The benchmark coefficients satisfy the unconditional estimate

~~~math
 \sum_{n\le X}|b_n^0-C_0c_n|^2\ll X\log^2(2X),\qquad
 \sum_{n\le X}c_n^2=\frac{X\log^3 X}{6\pi^2}+O(X\log^2(2X)).
 \tag{1}
~~~

For the unrestricted coefficients put $`R(X)=(\sum_{n\le X}|b_n-C_0c_n|^2/\sum_{n\le X}c_n^2)^{1/2}`$. If the benchmark has least measure then $`R(X)\ll1/\sqrt{\log(2X)}`$. If a drop occurs then $`\liminf R(X)\ge56\log2-C_0>40\log2`$. An unattained infimum gives $`R(X)\to\infty`$. Thus an upper bound of $`40\log2`$ for $`R(X)`$ along one unbounded sequence would exclude every drop. The estimate for the unrestricted coefficients on that sequence remains open. The square in (1) weights indices with many divisors heavily, so convergence on a set of natural density one alone does not give (1).

## Cancellation in two divisor variables

Write $`e(t)=\exp(2\pi i t)`$ and $`\|t\|=\mathop{\mathrm{dist}}(t,\mathbb Z)`$. For the four independent neutral-root arguments $`\theta\in(\mathbb R/\mathbb Z)^4`$ of the benchmark there exist a mean-zero Lipschitz function $`f`$ on the four-torus and $`0<\rho<1`$ such that

~~~math
 u_m^0-C_0=f(m\theta)+O(\rho^m),\qquad
 \|j\cdot\theta\|\gg (1+|j|_\infty)^{-D}
 \quad(0\ne j\in\mathbb Z^4)
~~~

for a fixed $`D\ge1`$. The first statement follows by separating expanding and contracting roots. The second follows from the linear-forms bound for the four fixed algebraic neutral roots and their multiplicative independence modulo torsion. [Torus formula and finite-type estimate](../2026-12-16/the-divisor-term-at-the-cusp-of-the-unrestricted-score-series.md#the-second-term-and-the-first-drop)

For dyadic $`A,G\ge1`$, let $`M=\min(A,G)`$. There exist $`B,\eta>0`$ such that for every integer $`K\ge1`$ with $`M\ge(2K)^B`$,

~~~math
 \frac1G\sum_{G\le g<2G\atop g\ {\rm odd}}
 \sup_{A\le U\le 2A}
 \left|\sum_{A\le a\lt U\atop a\ {\rm odd}}
              \frac{f(Kga\theta)}a\right|\ll M^{-\eta}.
 \tag{2}
~~~

For every $`M,K`$ the same left side is $`O(1)`$. To prove the saving set $`s=1/[16(D+1)]`$, $`B=1/s`$, $`\epsilon=s/32`$ and $`R=\lfloor M^\epsilon\rfloor`$. Convolve $`f`$ with a product of four Fejér kernels of order $`R`$. Their first absolute moments give uniform error $`O(\log(2R)/R)`$. The resulting polynomial has zero constant term and $`O(R^4)`$ bounded coefficients. For each frequency $`j\ne0`$ in it, geometric summation on odd $`a`$ followed by partial summation bounds its contribution before multiplication by the coefficient by

~~~math
 \ll\min\{1,(A\|2gKj\cdot\theta\|)^{-1}\},
~~~

uniformly in $`U`$. For $`1\le h\le G^s`$, the mean of $`e(2hgKj\cdot\theta)`$ over odd $`g\in[G,2G)`$ has absolute value $`\ll(hK|j|_\infty)^D/G\ll G^{-1+3sD}`$. Here the odd mesh contributes a factor four in the Diophantine denominator, absorbed in the constant. The Erdős–Turán inequality with cutoff $`\lfloor G^s\rfloor`$ bounds the interval discrepancy by $`O(G^{-s})`$. The proportion with $`\|2gKj\cdot\theta\|\le M^{-s/2}`$ is therefore $`O(M^{-s/2})`$. On the remainder the geometric bound is $`O(M^{-1+s/2})`$. Multiplying by $`O(R^4)`$ leaves a power saving, as does the Fejér approximation error. This proves (2). [Erdős–Turán inequality, Theorem F.3](https://personal.science.psu.edu/rcv4/Vol2/Vol2.pdf#page=406)

## The sharp cutoff and its normalization

Fix $`v\ge0`$, write $`Z=X/2^v\ge1`$, and sum over odd $`w\le Z`$. The $`O(\rho^m)`$ term contributes $`O(1)`$ at each coefficient since $`\sum_{d\mid w}\rho^{2^v d}\le\sum_{m\ge1}\rho^m`$. For the torus term, expand the square and write two divisors of $`w`$ as $`ga,gb`$ with $`(a,b)=1`$. Then $`w=gabt`$ with $`g,a,b,t`$ odd. The number of admissible $`t`$ equals $`Z/(2gab)+O(1)`$ when $`gab\le Z`$. The error totals $`O(Z\log^2(2Z))`$ since $`f`$ is bounded and at most $`Z(1+\log Z)^2`$ triples occur.

In the main term remove the condition $`(a,b)=1`$ using $`\sum_{k\mid(a,b)}\mu(k)`$. After replacing $`a,b`$ by $`ka,kb`$, the term for each odd $`k`$ carries a factor $`1/k^2`$. Its weighted triple sum has cutoff $`gab\le Z/k^2`$ and observables $`f(Kga\theta)\overline{f(Kgb\theta)}`$ with $`K=2^v k`$. Fix $`b`$ and split $`g,a`$ into dyadic intervals. For each $`g`$ the cutoff on $`a`$ gives an initial segment. Bound the second observable in absolute value and use (2) on the first, with $`1/g\le1/G`$. Each box costs $`O(1)`$ when $`\min(A,G)<(2K)^B`$ and $`O(\min(A,G)^{-\eta})`$ otherwise. For each fixed value of the smaller dyadic exponent there are $`O(\log(2Z))`$ boxes. The total over boxes is therefore $`O((1+\log(2K))\log(2Z))`$. The remaining harmonic sum over $`b`$ costs $`O(\log(2Z))`$. Summing over $`k`$ and restoring $`Z/2`$ gives

~~~math
 \sum_{w\le Z\atop w\ {\rm odd}}
 \left|\sum_{d\mid w}f(2^v d\theta)\right|^2
 \ll (1+v)Z\log^2(2Z).
~~~

Adding the squared error from the exponential remainder and summing over $`v`$ proves the first estimate of (1), since $`\sum_{v\ge0}(1+v)2^{-v}<\infty`$.

For the second estimate use $`\sum_{j\ge0}(j+1)^2t^j=(1+t)/(1-t)^3`$. Replacing the factor at two by $`(1-t)^{-1}`$ shows that the Dirichlet series of $`c_n^2`$ is the series of $`\tau(n)^2`$ times $`(1-2^{-s})^2/(1+2^{-s})`$. The latter quotient has coefficients supported on powers of two, bounded in absolute value by four. Convolve the classical estimate $`\sum_{n\le X}\tau(n)^2=X\log^3 X/\pi^2+O(X\log^2(2X))`$ with these coefficients. The main constant is multiplied by the value $`1/6`$ of the quotient at $`s=1`$. The first three logarithmic moments of the convolution coefficients weighted by $`1/n`$ converge absolutely, giving the stated error. [Divisor-square leading constant, Wolpert](https://www.math.umd.edu/~swolpert/preprints/Automorphic.pdf#page=1) · [Mean-square remainder, Jia and Sankaranarayanan](https://arxiv.org/abs/1311.4041)

## What a drop forces in this norm

If the benchmark is optimal then $`u_m=u_m^0`$ for all sufficiently large $`m`$. The finitely many exceptions give $`b_n-b_n^0=O(1)`$ uniformly. Applying (1) proves the rate for $`R(X)`$. After a drop every sufficiently late winner has degree at least 56 and root squaring gives $`u_m\ge56\log2`$ there. Thus $`b_n\ge (56\log2)c_n-O(1)`$ uniformly, since only finitely many sampled widths can be exceptions. The triangle inequality in the Euclidean norm gives

~~~math
 R(X)\ge56\log2-C_0-O\!\left(\sqrt{X}\Big/
                       \sqrt{\sum_{n\le X}c_n^2}\right).
~~~

When the infimum is unattained, the least winning degree tends to infinity. The same lower bound applies with any fixed positive constant in place of $`56\log2`$ and a constant in the error that may depend on it. This proves divergence. [Pointwise score comparison and degree alternatives](a-first-drop-test-at-every-fourier-index-and-the-prime-width-it-certifies.md#pointwise-bounds-before-averaging)
