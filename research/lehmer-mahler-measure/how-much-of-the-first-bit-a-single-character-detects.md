# How much of the first bit a single character detects

Let $`\varepsilon_0,\ldots,\varepsilon_{n-1}`$ be independent fair signs, $`Y_n(x)=\sum_{j<n}\varepsilon_j x^j`$, and $`A_n(x)`$ the optimal accuracy for predicting $`\varepsilon_0`$ from $`Y_n(x)`$. For $`x\in\mathbb F_p^\times`$ put
```math
 B_n(x)=\max_{\xi\in\mathbb F_p}
 \left|\mathbb E\big[\varepsilon_0\,e^{2\pi i\xi Y_n(x)/p}\big]\right|.
```
For an algebraic unit use the same definition with all additive characters of $`\mathbb Z[\alpha]`$. The full prediction advantage on the correlation scale is $`2A_n-1`$. The signed observation is an invertible affine change of the binary observation for odd $`p`$.

For a fixed nontorsion unit $`\alpha`$ with $`H=\log M(\alpha)`$, let $`n=\lfloor c\log p\rfloor`$ with $`cH<1`$. At every prime admitting a reduction $`x`$ of $`\alpha`$, uniformly in the root, the optimal single-character correlation converges to the native limit $`B_\infty(\alpha)`$. Relative to full prediction,
```math
 \frac{B_\infty(\alpha)}{2A_\infty(\alpha)-1}
 =\sqrt{\frac{\pi}{2e}}+O(H)\qquad(H\downarrow0).
\tag{1}
```
The prime limit is taken at fixed unit, before the small-measure limit. Thresholding a suitable sine instead gives the sign of the native linear predictor in probability. At growing degrees the same lattice comparison yields an all-prime equivalent of Lehmer's conjecture using only multipliers with a short signed relation, stated below.

## A sharp native bound for a single frequency

Write $`b=\sqrt{1-e^{-2H}}`$. The contracting conjugates give a real linear statistic $`L_n=\sum_{j<n}c_j\varepsilon_j`$ determined by $`Y_n(\alpha)`$, with $`c_0=b^2`$, $`|c_j|\le b^2`$, and $`\sum_{j\ge0}c_j^2=b^2`$. If $`m_n=\mathbb E(\varepsilon_0\mid Y_n(\alpha))`$, then $`\limsup_n\|m_n-L_n\|_2=O(b^3)`$ and $`2A_\infty-1=b\sqrt{2/\pi}+O(b^3)`$. Finite-length errors in these last two estimates may depend on the unit. [Stable projection and posterior estimate](reading-the-first-bit-of-a-geometric-subset-sum.md#the-first-sign-and-its-linear-predictor).

The character $`\exp(iL_n/b)`$ gives correlation
```math
 \sin b\prod_{1\le j\lt n}\cos(c_j/b)\ \ge\ c_1 b
\tag{2}
```
at every length and every $`H>0`$, for an absolute $`c_1>0`$. Indeed the angles have magnitude at most one and sum of squares at most one, so $`-\log\cos t\le C t^2`$ on this range. For small $`b`$, expanding $`\log\cos t=-t^2/2+O(t^4)`$ gives the limiting value $`b/\sqrt e+O(b^3)`$.

For the opposite inequality normalize $`L_n`$ to variance one, with coefficients $`a_j`$ and $`q=\max|a_j|`$. As $`n\to\infty`$ the normalizing factor tends to $`b`$ and $`\limsup q\le b`$. Even if all character phases are freely chosen, their correlation with this normalized linear form is at most $`e^{-1/2}(1+O(q^2))`$ as $`q\downarrow0`$. To prove it, remove zero coefficients and maximize
```math
 \sum_j |a_j|\sin\theta_j\prod_{i\ne j}\cos\theta_i
 \quad (0\le\theta_i\le\pi/2).
```
The test $`\theta_j=|a_j|`$ gives a positive absolute lower bound. A maximizing point with a cosine zero gives at most $`q`$, and a zero angle with positive coefficient has positive inward derivative when all cosines are positive. Thus for small $`q`$ a maximizer is interior. Setting $`T=\sum_j |a_j|\tan\theta_j`$, differentiation gives $`\sin\theta_j\cos\theta_j=|a_j|/T`$ and $`\sum_j\sin^2\theta_j=1`$. The objective is $`T\prod_j\cos\theta_j`$, so $`T`$ is bounded below. Each sine or its corresponding cosine is therefore $`O(q)`$. If $`\cos\theta_i=O(q)`$, Cauchy–Schwarz bounds the objective by $`q+\cos\theta_i(\sum_{j\ne i}\sin^2\theta_j)^{1/2}=q+\cos^2\theta_i`$, a contradiction. Hence all sines are $`O(q)`$. Now $`T\le(\sum_j\tan^2\theta_j)^{1/2}\le1+O(q^2)`$ and $`\prod_j\cos\theta_j\le e^{-1/2}`$.

A genuine character has the same expectation against $`m_n`$ as against $`\varepsilon_0`$. Replacing $`m_n`$ by $`L_n`$ costs $`O(b^3)`$ in the length limit. The native maxima decrease with $`n`$, by the extra cosine factor for each fixed character. This proves $`B_\infty=b/\sqrt e+O(b^3)`$ and (1).

## Approximation by actual prime-field characters

Let $`D=[\mathbb Q(\alpha):\mathbb Q]`$, $`n\ge D`$, and $`v_j\in\mathbb Z^D`$ be the power-basis coordinates of $`\alpha^j`$. Set $`G_n=\sum_{j<n}v_jv_j^{\mathsf T}`$. The kernel lattice $`I`$ of reduction at $`x`$ has index $`p`$. The Euclidean dual $`I^*`$ modulo $`\mathbb Z^D`$ consists exactly of the characters of this reduction, expressed in turns. Every nonzero $`w\in I`$ has algebraic norm divisible by $`p`$. Express $`w=\sum_{j<n}u_jv_j`$ using real coefficients of minimum Euclidean norm $`t=\|G_n^{-1/2}w\|`$. At each embedding its magnitude is at most $`t\sqrt n\max(1,|\sigma\alpha|^{n-1})`$. The product over embeddings yields $`t\ge n^{-1/2}(p/e^{(n-1)H})^{1/D}`$.

Euclidean transference bounds the covering radius of a lattice times the shortest nonzero length in its dual by $`D/2`$. Applied to $`G_n^{1/2}I^*`$, it approximates every native character by some $`\xi`$ with Euclidean error in its list of $`n`$ angles, measured in radians after choosing lifts, at most
```math
 R_{n,p}=\pi D\sqrt n\,\left(e^{(n-1)H}/p\right)^{1/D}.
\tag{3}
```
For independent signs the expected absolute error of their total phase is at most this Euclidean error by Cauchy–Schwarz. Since every modular character pulls back to a native one, $`0\le B_n(\alpha)-B_n(x)\le R_{n,p}`$. In particular the finite bound $`B_n(x)\ge c_1 b-R_{n,p}`$ needs no estimate of the sum of the absolute values of the predictor coefficients. For a fixed unit at $`cH<1`$ the right side of (3) tends to zero. At the same time the full native binary partition transfers exactly, since every nonzero signed difference has absolute norm at most $`n^D e^{(n-1)H}<p`$. [Banaszczyk, *New bounds in some transference theorems in the geometry of numbers*](https://doi.org/10.1007/BF01445125).

In fact, for every fixed threshold strictly below $`B_\infty(\alpha)`$, at least $`p^{1-cH-o(1)}`$ distinct frequencies exceed it at these reductions. Take a small fixed-radius ball in the $`G_n`$ metric about a maximizing native character. The correlation changes by at most $`2\pi`$ times the radius. The dual lattice has covolume $`\sqrt{\det G_n}/p`$ in that metric, and its Voronoi cells have radius $`o(1)`$. Covering a concentric ball of half the radius therefore supplies $`\gg_{\alpha}p/\sqrt{\det G_n}`$ frequencies, with the implied constant also depending on the threshold. Radius below $`1/4`$ in turns prevents duplicates modulo $`\mathbb Z^D`$, since the first $`D`$ power vectors form the coordinate basis. Hadamard in conjugate coordinates gives $`\sqrt{\det G_n}\ll_\alpha n^{D/2}e^{(n-1)H}`$. The earlier heat bound also gives the matching upper exponent for every fixed positive correlation threshold: a product of cosines bounded away from zero bounds the total Laplacian energy at the doubled frequency. [Heat bound and fixed-source trace ellipsoids](how-the-mahler-measure-governs-small-set-expansion-in-prime-fields.md).

For the interval decision rule, at fixed unit the coefficients $`c_j`$ are absolutely summable by stability. Choose $`s_\alpha>0`$ so $`|s_\alpha L_n|\le\pi/2`$ on every word. Approximate the character $`e^{i s_\alpha L_n}`$ by (3). The total error on every word is at most $`\sqrt n R_{n,p}=o(1)`$. The limiting Rademacher sum $`L_\infty`$ has no atom: its coefficients form an invertible linear recurrence, so infinitely many are nonzero, and the largest atom on any $`j`$ nonzero terms is at most $`2^{-j}\binom{j}{\lfloor j/2\rfloor}`$ by the antichain bound after reversing negative signs. Thus guessing by the sign of the imaginary part of this modular character agrees in probability with guessing by $`\mathop{\mathrm{sign}}L_n`$. Its limiting Bayes regret is $`O(H^{3/2})`$ by the posterior approximation. This decoder tests membership in a single semicircle.

At finite length there is a second lower bound involving only the degree. Write $`\ell_n=v_0^{\mathsf T}G_n^{-1}v_0`$. Removing the first observation from the Gram matrix gives $`1-\ell_n=\det G_{n-1}/\det G_n`$, since multiplication by the unit acts by a unimodular matrix $`T`$. These leverages decrease with $`n`$. The inequality $`\det(U+V)^{1/D}\ge\det(U)^{1/D}+\det(V)^{1/D}`$ for positive definite matrices, applied to $`G_{2n}=G_n+T^nG_n(T^n)^{\mathsf T}`$, gives $`\det G_{2n}\ge2^D\det G_n`$. Comparing to the product of the $`n`$ successive determinant ratios yields $`\ell_n\ge1-2^{-D/n}`$, including $`n=D`$ when $`\ell_D=1`$. The native phases $`a_j=v_0^{\mathsf T}G_n^{-1}v_j/\sqrt{\ell_n}`$ satisfy $`\sum a_j^2=1`$ and $`a_0=\sqrt{\ell_n}`$. The sine-product bound in (2) thus gives $`B_n(\alpha)\gg\sqrt{D/n}`$ uniformly in degree and signature. Together with (3), it gives an actual modular witness whenever the transfer error is smaller than this lower bound.

## A one-character criterion at all primes

Put $`R=\lfloor\log\log p\rfloor`$. Call $`x`$ eligible here if its order is at least $`(\log_2 p)^2`$ and it is a zero of a nonzero polynomial with coefficients in $`\{-1,0,1\}`$ and width at most $`R`$ (largest exponent minus smallest exponent). Then **Lehmer's conjecture is equivalent to the existence of an absolute $`\eta>0`$ such that at every sufficiently large prime, every eligible $`x`$ has $`B_n(x)\ge\eta`$**, with $`n=\lfloor\sqrt{\log p}\rfloor`$. The same equivalence holds for each fixed $`0<\kappa<2`$ with
```math
 n=\left\lfloor\frac{\kappa\log p}{\log(R+1)}\right\rfloor .
\tag{4}
```

After removing an initial power, choose an irreducible integral factor $`P`$ of the signed polynomial that vanishes at $`x`$ modulo $`p`$. It is monic up to sign with unit constant term, $`D\le R`$, and $`H\le\tfrac12\log(R+1)`$ by the Euclidean coefficient bound. It is nontorsion: a cyclotomic polynomial of degree at most $`R`$ has order at most $`2R^2`$, and its reduced roots have order at most that number. At either specified length there is a fixed positive margin in $`(n-1)H\le(1-\gamma)\log p`$, while $`D\log n=o(\log p)`$. Thus all $`n`$-place binary equalities transfer by the norm bound above and (3) tends uniformly to zero. A uniform Mahler gap now gives the asserted one-character advantage by (2).

Conversely, on failure of Lehmer choose a fixed nontorsion unit of sufficiently small $`H`$ so that its limiting Bayes correlation is below the proposed $`\eta`$. It has a signed relation of some fixed width, since its binary support at length $`j`$ has at most $`C_\alpha(j+1)^{O_\alpha(1)}e^{jH}<2^j`$ values for large $`j`$. At a positive-density set of primes its minimal polynomial has a root, by Chebotarev. In a dyad the primes with a reduced root of order below the cutoff divide the product of $`|N(\alpha^j-1)|`$ up to $`j\le(\log_2(2p))^2`$; the sum of the logarithms is polynomial in $`\log p`$. Deleting these primes preserves positive lower density. At the remaining roots the fixed relation has width at most $`R`$ eventually and reduction can only decrease Bayes accuracy. Hence their single-character correlations are eventually below $`\eta`$. This also disproves the density-one version of the assertion under failure of Lehmer. [Native support and the order deletion](reading-the-first-bit-of-a-geometric-subset-sum.md#transferring-the-test-to-a-prime-cycle).

## A logarithmic window with a support alternative

For any fixed $`c>0`$ let $`n=\lfloor c\log p\rfloor`$ and choose
$`0<\delta<\min(1,c\,I(1/c))`$, where $`I`$ is the increasing binary-atom rate with $`I(0)=0`$. On a density-one set of primes every eligible $`x`$ with $`|S_n(x)|\le p^\delta`$ has a label with $`H\le(1-\gamma)/c`$ for some fixed $`\gamma>0`$. Here $`S_n`$ denotes the unsigned binary support. In particular Lehmer is equivalent to the existence of $`\eta>0`$ such that on a density-one set of primes **every eligible multiplier either has $`|S_n(x)|>p^\delta`$ or has $`B_n(x)\ge\eta`$**. [Monotone native atom bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber).

If a short native label already satisfies $`|S_n(\alpha)|\le 2p^\delta`$, the implication $`I(H)\le\delta/c+o(1)`$ and hence (3) hold at every reduction prime. The exceptional primes in the next argument enter only when the smallness assumption is made on the reduced support.

Indeed on $`X<p\le2X`$ only $`X^{o(1)}`$ irreducible factors arise from all signed words through the maximum allowed width, since the number of words is $`O(3^{R+O(1)})`$ and each has at most $`R+O(1)`$ factors. There are $`O_c(1)`$ lengths. For each factor and length choose one binary representative for every distinct native value, and draw two independently and uniformly from these values. Each nonidentical pair has nonzero difference of log absolute norm at most $`D\log n+(n-1)H`$. Summing over all primes in the dyad the probability of a nonidentical pair colliding at any reduction of this label costs $`O_c(\log(R+2))`$. For a reduction with support size at most $`p^\delta`$, collision probability is at least $`p^{-\delta}`$. If native size exceeds $`2p^\delta`$, at least $`1/(2(2X)^\delta)`$ is contributed by nonidentical pairs. Markov's inequality over all labels and lengths discards at most $`X^{\delta+o(1)}`$ primes. At the remaining reductions native size is at most $`2p^\delta`$, so $`I(H)\le\log(2p^\delta)/n=\delta/c+o(1)<I(1/c)`$. This proves the required margin. Formula (3) and (2) prove the character alternative. Under failure of Lehmer choose the fixed source in the preceding converse also to satisfy $`cH<\delta`$, so that its support is at most $`p^\delta`$ for all large $`p`$.
