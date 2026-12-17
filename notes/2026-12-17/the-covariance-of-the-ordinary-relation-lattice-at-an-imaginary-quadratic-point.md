# The covariance of the ordinary relation lattice at an imaginary quadratic point

For a list $`g_1,\ldots,g_n`$ in a finite abelian group let $`Y`$ count its distinct binary subset sums and let $`L=\{v\in\mathbb Z^n:\sum v_jg_j=0\}`$. Write $`\Sigma_L(T)`$ for the covariance under weights proportional to $`e^{-\pi T\|v\|^2}`$ on $`L`$. Put $`Z_T=\sum_{k\in\mathbb Z}e^{-\pi T k^2}`$, let $`v_T`$ be the variance of this one-dimensional law, and define

~~~math
 D_T=I-\Sigma_L(T)/v_T .
~~~

For integer $`T`$ the point $`\tau=iT`$ of the theta parameter is imaginary quadratic. At $`T=1`$ the matrix has the two exact expressions

~~~math
 0\preceq D_1=I-4\pi\Sigma_L(1)=4\pi\Sigma_{L^*}(1)-I\preceq I.
~~~

**Subset-sum bounds.** Let $`d`$ be the most sites whose binary subsums are all distinct. For every $`T\ge1`$ and every list,

~~~math
 \frac{v_T}{2}\mathop{\rm tr}D_T\le\ln Y,\qquad
 d\ln(3/2)\le n\ln Z_T+(\ln3)\mathop{\rm tr}D_T.                       \tag{1}
~~~

Uniform exponential growth on a family of lists is equivalent to a uniform positive lower bound on $`\mathop{\rm tr}D_T/n`$ at **one fixed positive integer $`T`$**. The chosen height may depend on the growth exponent. For a geometric list $`g_j=x^{j-1}`$ in a prime field, $`x\ne0`$, every individual coordinate satisfies

~~~math
                    (D_T)_{ii}\le\frac{4\ln Y}{nv_T}.                   \tag{2}
~~~

In particular, a deficit $`\delta`$ at any single marked coordinate at the self-dual point implies $`Y\ge\exp(\delta n/(16\pi))`$.

**A small trace produces a marked unit.** At a prime $`p`$ take $`n=\lceil\log_2p\rceil\ge100`$ and assume $`\varphi(\mathop{\rm ord}_p x)>n/2`$. If $`\mathop{\rm tr}D_1/n\le10^{-6}`$, then some monic irreducible nontorsion unit polynomial $`P`$ has $`P(x)=0\bmod p`$ and $`M(P)<7/6`$. This beats the degree-ten benchmark. For any fixed $`T\ge1`$, a sequence of these inputs with $`\mathop{\rm tr}D_T=o(n)`$ yields marked units of degree $`o(n)`$ with $`\ln M(P)\le\ln Z_T+o(1)`$. The order hypothesis includes orders above $`\sqrt p`$ at sufficiently large primes. Whether any input passes the small-trace test or some fixed height has a uniform positive trace fraction remains open. [Finite-field order ranges](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md)

## The covariance and the scalar return probability

Differentiating Poisson summation for a positive-definite quadratic form at $`TI`$ gives

~~~math
 \Sigma_L(T)=\frac{I}{2\pi T}-T^{-2}\Sigma_{L^*}(1/T).
~~~

The derivatives of the determinant and inverse matrix on the dual side give the two terms. Applying this to $`\mathbb Z`$ at $`T=1`$ gives $`v_1=1/(4\pi)`$. For positivity, decompose $`\mathbb Z^n`$ into cosets of $`L`$. The covariance on every shifted lattice coset dominates that on the centered coset in positive semidefinite order, by the shifted Gaussian covariance inequality after rescaling. Total covariance now gives $`\Sigma_L(T)\preceq v_T I`$. Nonnegativity of $`\Sigma_L`$ gives $`D_T\preceq I`$. [Regev and Stephens-Davidowitz, Corollary 3.2](https://arxiv.org/pdf/1502.04796#page=5)

Let $`G`$ be the return probability $`\sum_{v\in L}e^{-\pi T\|v\|^2}/Z_T^n`$. Set $`q=e^{-\pi T}<1/20`$. For a character $`\chi`$ chosen uniformly in the dual group put $`u_i=\sin^2(\arg\chi(g_i)/2)`$. Jacobi's product and orthogonality give

~~~math
 G=\mathbb E_\chi\prod_i h_T(u_i),\qquad
 h_T(u)=\prod_{\ell\ge1,\ \ell\ {\rm odd}}(1-\lambda_\ell u),\qquad
 \lambda_\ell=\frac{4q^\ell}{(1+q^\ell)^2}.
~~~

The sum of the $`\lambda_\ell`$ is at most $`4q/(1-q^2)<1`$. Concavity of $`\ln`$ gives $`h_T(u)\ge1-u`$ by comparing each factor with $`(1-u)^{\lambda_\ell}`$. Thus $`G`$ dominates the fair binary collision probability and $`G\ge1/Y`$ by Cauchy–Schwarz. Its zero-vector term gives $`G\ge Z_T^{-n}`$. Let $`\nu`$ be the probability on characters with density $`\prod_i h_T(u_i)/G`$ relative to uniform. [Jacobi product](https://dlmf.nist.gov/20.5.E3) · [Scalar theta bound for binary collisions](../2026-12-16/the-centered-theta-value-of-the-original-relation-lattice-and-binary-collisions.md)

The temperature derivative at a single site satisfies

~~~math
 \pi v_T u\ \le\ \partial_T\ln h_T(u)\ \le\ 2\pi[-\ln h_T(u)] .
~~~

For the lower bound keep the first term of the derivative. Its coefficient of $`\pi u`$ is at least $`\lambda_1(1-q)/(1+q)\ge 3q`$, whereas $`v_T\le2\sum_{k\ge1}k^2q^k=2q(1+q)/(1-q)^3<3q`$. For the upper bound use $`-\ln h_T(u)\ge\lambda_1u`$. The coefficient of $`\pi u`$ is at most $`\sum_{\ell\ {\rm odd}}\ell\lambda_\ell/(1-\lambda_\ell)`$, bounded by $`4q(1+q^2)/((1-4q)(1-q^2)^2)\le2\lambda_1`$. Absolute convergence permits differentiating these products.

Varying only the temperature of site $`i`$ gives $`\pi v_T(D_T)_{ii}=\mathbb E_\nu\partial_T\ln h_T(u_i)`$. In particular $`\mathbb E_\nu\sum_i u_i\le\mathop{\rm tr}D_T`$. Relative entropy of $`\nu`$ against uniform is nonnegative, so $`\mathbb E_\nu[-\sum_i\ln h_T(u_i)]\le-\ln G`$. Summing the upper derivative bound proves the first inequality of (1).

## Dissociated sites give the converse at a fixed height

For a dissociated $`d`$-site set $`J`$ the nonnegative Riesz product $`\prod_{j\in J}(1+\frac12\cos(\arg\chi(g_j)))`$ has mean one under uniform characters. Indeed its expansion has only one constant term by dissociation. Each logarithmic factor is $`\ln(3/2)+\ln(1-2u_j/3)\ge\ln(3/2)-u_j\ln3`$ by concavity. The expectation of the logarithm of any positive mean-one function under $`\nu`$ is at most the relative entropy of $`\nu`$ against uniform. Here that entropy is at most $`-\ln G\le n\ln Z_T`$. Combining with $`\mathbb E_\nu\sum u_j\le\mathop{\rm tr}D_T`$ proves the second inequality of (1).

Taking the lexicographically first representative for each sum gives a binary family of size $`Y`$ whose shattered coordinate sets are dissociated. Indeed, if there were a signed collision supported in a shattered set, one could improve any representative matching its lexicographically larger pattern at the differing sites. Sauer–Shelah then gives $`Y\le\sum_{k\le d}\binom nk`$. If $`Y\ge e^{\alpha n}`$ with $`0<\alpha\le\ln2`$, this forces $`d/n\ge\beta`$, where $`-\beta\ln\beta-(1-\beta)\ln(1-\beta)=\alpha`$ and $`0<\beta\le1/2`$. Choose one integer $`T`$ with $`\ln Z_T<\beta\ln(3/2)/2`$. Now (1) gives $`\mathop{\rm tr}D_T/n\ge\beta\ln(3/2)/(2\ln3)`$ on the entire family. The reverse implication is the first bound in (1). [Subset-sum shattering argument](../2026-12-16/a-common-set-of-binary-positions-with-large-overlap-in-every-power-direction.md)

## A single prescribed site

When coordinates outside any subword are fixed under the full return law, those inside have a discrete Gaussian on a coset of the subword relation lattice. By the shifted covariance inequality and total covariance, the projected covariance dominates that on the centered subword. Thus a given site's diagonal deficit can only decrease on enlarging its word. For geometric lists, translating a subword in the exponent multiplies its evaluation by a nonzero scalar and preserves its lattice. Write $`G_k`$ for the Gaussian return probability of a $`k`$-site block and $`b_k`$ for its last-site deficit. Prepending one site shows $`b_k`$ decreases with $`k`$.

The character law for length $`k`$ is obtained by tilting the law for the first $`k-1`$ sites by $`h_T(u_k)`$, normalized by $`G_k/G_{k-1}`$. By nonnegativity of the new relative entropy, $`\mathbb E_{\nu_k}[-\ln h_T(u_k)]\le\ln(G_{k-1}/G_k)`$. Hence $`v_T b_k\le2\ln(G_{k-1}/G_k)`$. Sum from $`1`$ to $`m`$ with $`G_0=1`$. Monotonicity gives $`m v_T b_m\le2\ln(1/G_m)\le2\ln Y_m`$, where $`Y_m`$ counts sums on the block. The same holds at the first site, by dropping the first site and using translated blocks. Each prescribed site is an endpoint of a subword of length at least $`n/2`$. Applying the subword comparison and $`Y_m\le Y`$ proves (2).

## Lifting a small trace at an actual prime

Write $`R^2=\mathop{\rm tr}D_T/2`$. Because $`\sin^2(\pi a)\ge4\|a\|_{\mathbb R/\mathbb Z}^2`$, Markov's inequality gives tilted probability at least $`1/2`$ to the ball of frequencies with $`\sum_{j<n}\|\xi x^j/p\|_{\mathbb R/\mathbb Z}^2\le R^2`$. If $`R=0`$ the same statement follows from zero expectation. Each tilted density relative to uniform is at most $`1/G`$. Thus the number $`B`$ of these frequencies satisfies

~~~math
               \Delta_0=\ln(p/B)\le n\ln Z_T+\ln2 .
~~~

We use the finite prefix-lattice bound with auxiliary parameters $`w>2\ln p/n`$, $`U\ge2`$, $`K=(1-e^{-1/(2e)})^{-1}`$, $`g^2=2eUe^{2w}`$ and $`s=w-\ln K-2\ln2>0`$. Either $`\ln p\le\Delta_0+E`$, or a marked irreducible polynomial $`P`$ of degree $`d<\ln p/w`$ satisfies

~~~math
         n\ln M(P)+s d\le\Delta_0+E,\qquad E=\pi R^2 g^2+2ne^{-U}.     \tag{3}
~~~

The prefix argument applies to every radius: each of the $`B`$ frequencies contributes at least $`e^{-\pi g^2R^2}`$ at each prefix to the characteristic function of the Gaussian word of width parameter $`g`$. The stable-filtration fiber bound then gives $`\ln d_0+(w-\ln K)k\le\Delta_0+E`$ at every prefix, where $`d_0`$ is the low-slope determinant and $`k`$ is the high-slope rank. A prefix with $`k=0`$ has $`d_0=p`$. Otherwise the last two consecutive equal high ranks give a marked factor, with $`d\le k<\ln p/w`$, $`\ln M(P)<\ln p/n`$, and $`\ln d_0\ge(n-2k)\ln M(P)`$. These are precisely the estimates yielding (3). Since $`\ln p/n\le\ln2`$, the strict measure inequality makes $`P`$ monic with unit constant term after choosing the sign. A cyclotomic factor marking $`x`$ would have degree at least $`\varphi(\mathop{\rm ord}_p x)>n/2`$. [Prefix argument and Gaussian parameters](../2026-12-12/reading-a-small-degree-unit-from-the-number-of-large-binary-frequencies.md#a-direct-estimate-from-the-fourier-amplitudes) · [Finite bound on the marked degree](../../research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#a-finite-bound-involving-the-degree-and-the-measure) · [Stable-lattice estimate, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

At $`T=1`$ choose $`w=\ln32`$ and $`U=5`$. Then $`g^2=10240e`$ and $`K<8`$, giving $`s>0`$. Since $`e^{-\pi}<0.04322`$, summing the terms $`1+2q+2q^4/(1-q^5)`$ bounds $`Z_1`$ from above and gives $`\ln Z_1<0.084`$. If $`\mathop{\rm tr}D_1\le10^{-6}n`$, then

~~~math
   (\Delta_0+E)/n
     \le \ln Z_1+\frac{\ln2}{n}+2e^{-5}
                    +5120\pi e\,10^{-6}
     < 0.142+\frac{\ln2}{n}.
~~~

For $`n\ge100`$ this bound is below $`\ln(7/6)`$ and below $`\ln p/n`$, since $`\ln p>(n-1)\ln2`$. The polynomial alternative therefore holds, with $`M(P)<7/6`$.

For fixed $`T\ge1`$ and $`\mathop{\rm tr}D_T=o(n)`$, choose $`w,U\to\infty`$ slowly enough that $`R^2 Ue^{2w}=o(n)`$. Then $`E=o(n)`$ and $`\ln Z_T\le\ln Z_1<\ln2`$. Again only the polynomial alternative can hold. Formula (3) gives $`d=o(n)`$ and $`\ln M(P)\le\ln Z_T+o(1)`$. Finding such inputs or proving an extensive deficit in their place still requires an estimate on the arithmetic lists.

## A lower bound from one score at the same width

Keep $`n=\lceil\log_2p\rceil\ge100`$ and $`\varphi(\mathop{\mathrm{ord}}_p x)>n/2`$. Write $`G_n=\min_P2^{\deg P}\lVert P^{[n]}\rVert_1`$ for the ordinary integer score over nontorsion unit minimal polynomials, with roots raised to their $`n`$th powers. Let $`d_T=\mathop{\mathrm{tr}}D_T/n`$. For every $`T\ge1`$ and $`U\ge2`$, at this particular prime and multiplier one has

~~~math
 \frac{\ln G_n}{n}
 \le \ln Z_T+\frac{\ln2}{n}+2e^{-U}+16384\pi e\,U d_T.                   \tag{4}
~~~

Take $`w=\ln128`$ in (3). Then $`s=w-\ln K-2\ln2>2\ln2`$ since $`K<8`$. In the polynomial case test the marked unit itself. Multiplying the norms of its linear factors gives $`\ln G_n\le n\ln M(P)+2d\ln2\le\Delta_0+E`$. The same bound holds in the full-lattice case: testing the golden-ratio polynomial gives $`G_n\le16((1+\sqrt5)/2)^n<2^{n-1}<p`$ at these widths. Substituting $`R^2=nd_T/2`$ into $`E`$ proves (4).

For instance, at $`T=1,U=5`$, $`d_1\le 5\cdot10^{-8}`$ implies $`G_n<(7/6)^n`$ at the **original width**. The right side of (4) is below $`0.084+0.007+0.014+0.0351<\ln(7/6)`$. In this case the marked polynomial used above already has score below $`(7/6)^n`$. Conversely a single score inequality $`G_n\ge(7/6)^n`$ implies $`d_1>5\cdot10^{-8}`$ at every prime and multiplier meeting these hypotheses at width $`n`$. Formula (1) then gives $`Y>\exp(5\cdot10^{-8}n/(8\pi))`$ for all of them.

For the modular form assembled from the score thresholds, one prime with such a small trace would also force disjoint positive Fourier supports at the two cusps at threshold $`7/6`$. The trace at the prime is defined using the relation lattice of the original binary powers alone. [Square frequencies at the two cusps](common-square-frequencies-at-the-two-cusps-of-the-first-drop-series.md)

## The quantifiers in the prime-counting problem

For odd primes, the published largest allowed degree $`\lfloor\log_2p\rfloor`$ is $`n-1`$. The smaller binary supports are contained in this width-$`n`$ support. Applying (1) and the dissociated-site converse, the positive-gap conjecture is equivalent to the following statement. For **every** $`\epsilon>0`$ there exist a positive integer $`T`$ and $`\kappa>0`$ such that at most $`O_\epsilon(X^\epsilon)`$ primes $`p\le X`$ admit any $`x`$ with

~~~math
 \mathop{\mathrm{ord}}_p(x)\ge(\log_2p)(\log_2\log_2\log_2p),
 \qquad \mathop{\mathrm{tr}}D_T\le\kappa n.
~~~

To see the two implications, a prime outside the exceptional set for the published support bound has $`Y>p^\delta`$ at every allowed multiplier, hence $`Y\ge e^{\alpha n}`$ there for any fixed $`\alpha<\delta\ln2`$ at large $`p`$. The converse in (1) gives one height and a strictly positive trace fraction, and $`\kappa`$ can be chosen smaller. Conversely, if the normalized trace exceeds $`\kappa`$ on all those multipliers, (1) gives $`Y\ge e^{v_T\kappa n/2}>p^\delta`$ upon taking $`\delta<v_T\kappa/(2\ln2)`$. [Published counting equivalence, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

There is an unconditional count at each individual prime. Among the multipliers with $`\varphi(\mathop{\mathrm{ord}}_p x)>n/2`$, at most $`\exp(O(n/\ln n))`$ have $`d_1\le10^{-6}`$. Indeed each is a root of a monic irreducible polynomial of measure below $`7/6`$ and degree at most $`n/5`$, by (3) with $`w=\ln32`$. The count of these polynomials is $`\exp(O(n/\ln n))`$, and each contributes at most its degree in roots. Every remaining multiplier has $`Y>\exp(10^{-6}n/(8\pi))`$ by (1). A prime can still have an exceptional multiplier under this bound, which is the difficulty in the displayed prime-counting estimate. [Count of bounded-measure polynomials](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)
