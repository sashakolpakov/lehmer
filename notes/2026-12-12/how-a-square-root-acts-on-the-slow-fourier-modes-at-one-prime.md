# How a square root acts on the slow Fourier modes at one prime

At a prime $`p`$ write $`m=\lfloor(\log_2 p)/2\rfloor`$ and $`b=\lfloor\sqrt m\rfloor`$. Let $`A_n(z)`$ be the subset sums of the first $`n`$ powers, starting at one. Suppose that $`y`$ has order greater than $`p^{1/3}`$, that $`|A_b(y)|\le e^{0.20b}`$, and that $`x^2=y`$ in the prime field. The short prefix supplies a marked unit $`u`$ reducing to $`y`$, with degree $`d=O(\sqrt m)`$ and $`0<H=\log M(u)<0.204`$. The root $`x`$ selects a lift $`\omega`$ with $`\omega^2=u`$. Write $`e=[\mathbb Q(\omega):\mathbb Q(u)]`$, which is one or two. Then $`\log M(\omega)=eH/2`$. [Construction and uniqueness at the observed prime](recovering-roots-in-a-number-field-from-two-ordinary-counts-at-one-prime.md#a-model-valid-at-this-prime)

For the additive Fourier character indexed by $`h\in\mathbb F_p`$, define its unnormalized Cayley Laplacian energy and the number of starts of $`j`$ consecutive visits to its lowest band by

```math
 E_y(h)=\sum_{i=0}^{m-1}\sin^2(\pi h y^i/p),\qquad
 B=\{h:E_y(h)\le 1/m\},\qquad
 Z_j=\#\{h:x^a h\in B\text{ for all }0\le a\lt j\}.
```

The sine squares use any integer lifts. At every sufficiently large eligible prime, uniformly over both square roots and the entire indicated range,

```math
 \log(Z_1/p)=-mH+O(d\log m),\qquad
 \log(Z_j/p)=-(2m+j-2)eH/2+O(d\log m)
                   \quad(2\le j\le2m).                                      \tag{1}
```

In particular the logarithmic cost of the first step is $`O(d\log m)`$ when the square root belongs to the same field. It is $`mH+O(d\log m)`$ when adjoining the square root doubles the degree. Dobrowolski gives $`mH\gg m/(\log m)^3`$, so these costs are separated uniformly. For subsequent steps an additional $`s`$ visits cost $`seH/2+O(d\log m)`$ in the logarithm of the fraction of surviving starts, whenever the endpoints stay in (1). Every count in (1) exceeds $`p^{0.4}`$ for large $`m`$, since $`4(0.204)<0.6(2\log 2)`$. Thus deleting the trivial character preserves all the estimates.

## Fair Fourier moments give the count in a shrinking band

For a unit $`v`$ of degree $`f`$, write $`s=\log M(v)`$ and suppose its reduction is $`z`$. For width $`N`$ define

```math
 F_N(h)=\prod_{i=0}^{N-1}\cos^2(\pi h z^i/p),\qquad
 W_N(k)=p^{-1}\sum_h F_N(h)^k .
```

The latter is the collision probability of the sum of $`k`$ independent fair binary words at $`z`$. Its support is an image of the native words with digits from zero to $`k`$. In the real and imaginary components at the embeddings of $`v`$, these words lie in boxes of radii $`kN\max(1,|\sigma v|)^{N-1}`$. Partition each coordinate into intervals of length $`1/4`$. Two distinct algebraic integers cannot lie in the same product cell since their nonzero difference would have absolute norm less than one. Counting the cells and applying Cauchy–Schwarz gives

```math
             W_N(k)\ge \exp[-Ns-O(f\log(2kN))].                            \tag{2}
```

For the upper bound take $`k_0=\lceil2\log(2m)\rceil`$. The character sum tests signed words whose coefficients have absolute value at most $`k_0`$. Whenever $`f\log(k_0 N)+(N-1)s<\log p`$, their zero tests at $`v`$ and $`z`$ agree by the absolute norm bound. The native Gaussian comparison gives

```math
    W_N(k_0)\le e^{-Ns}
       \left(\frac{\Theta(k_0e^{-2s}/2)}{\Theta(k_0/2)}\right)^N,
       \qquad \Theta(t)=\sum_{a\in\mathbb Z}e^{-2\pi^2ta^2}.                \tag{3}
```

For $`s\le0.33`$ and $`N\le4m`$, its theta correction contributes $`O(1)`$ to the logarithm, since $`\pi^2 e^{-0.66}>5`$. The strict norm condition holds uniformly in (1), using $`f\le2d`$, $`s\le0.204`$ and $`N\le4m`$. [Native fair-convolution comparison, formula (6)](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

For $`j=1`$ use the $`m`$ sites of $`y`$. For $`j\ge2`$ take $`z=x`$ and $`N=2m+j-2`$. The union of the observed sites is exactly the first $`N`$ powers of $`x`$, since each translated window has site indices $`a,a+2,\ldots,a+2(m-1)`$. At a surviving start, every individual sine square is at most $`1/m`$, and their sum on the union is at most $`j/m\le2`$. Thus $`F_N(h)\ge e^{-4}`$ for large $`m`$, using $`\log(1-v)\ge-2v`$ on $`[0,1/2]`$. The same lower bound holds on the single window. Inequality (3) now bounds $`Z_j/p`$ above by $`e^{-Ns+O(\log m)}`$.

Conversely, any nonsurviving start has sine-square sum greater than $`1/m`$ somewhere on the union. Its contribution to $`F_N(h)^k`$ is at most $`e^{-k/m}`$. With $`k=4m^2`$, inequality (2) gives $`Z_j/p\ge e^{-Ns-O(f\log m)}-e^{-4m}`$. For (1) the second term is negligible. This proves the claimed profile with absolute implied constants.

## Exact independence of Fourier probes in the quadratic extension

Suppose $`e=2`$. Let $`P_0,P_1`$ be arbitrary complex trigonometric polynomials on the $`m`$ phase coordinates with exponents bounded in absolute value by $`m^C`$ in each coordinate, for any fixed $`C`$. Write $`t(h)=(hy^i/p\bmod1)_{0\le i<m}`$. At every sufficiently large eligible prime,

```math
 p^{-1}\sum_h P_0(t(h))P_1(t(xh))
   =\left(p^{-1}\sum_h P_0(t(h))\right)
    \left(p^{-1}\sum_h P_1(t(h))\right).                                  \tag{4}
```

Indeed each monomial tests $`D_0(y)+xD_1(y)=0`$ with bounded integer coefficients. Its native lift has absolute norm at most $`(2m^{C+1})^{2d}e^{2mH}`$, strictly below $`p`$ for all large $`m`$. Independence of $`1,\omega`$ over $`\mathbb Q(u)`$ makes the single joint zero equivalent to two separate zeros. Orthogonality and linearity prove (4).

Conversely, take $`P_i(t)=\prod_a \cos^{2k_0}(\pi t_a)`$ at a same-field root. The left side of (4) equals $`W_{2m}(k_0)`$ at $`x`$, while the two individual means are $`W_m(k_0)`$ at $`y`$. Equations (2) and (3) give

```math
 \log\frac{\mathbb E[P_0(t(h))P_1(t(xh))]}
                {\mathbb E[P_0(t(h))]\,\mathbb E[P_1(t(xh))]}
                  =mH+O(d\log m).
```

Thus ordinary fair Fourier factors at logarithmic convolution order distinguish exact factorization from exponential excess at a single prime. The indicator counts in (1) concern the actual band and use no approximation to (4).

## Consequences for an improvement at fixed spacing two

If $`2\log|A_m(x)|/\log|A_m(y)|\le 2-\delta`$ for any fixed positive $`\delta`$, the independent-lane support estimate forces $`e=1`$ at all sufficiently large eligible primes. Consequently every near-equality for the elementary support inequality has $`Z_2/Z_1\ge e^{-O(d\log m)}`$ together with the full profile (1). Conversely, an extensive escape estimate $`Z_2/Z_1\le (Z_1/p)^\eta`$ for any fixed $`0<\eta<1`$ at every eligible mark on a density-one set would force the square-root test there and yield $`H_*\ge0.10`$. This escape estimate remains open at the prefix cap $`0.20`$. [Independent-lane inequality and the converse square-root test](recovering-roots-in-a-number-field-from-two-ordinary-counts-at-one-prime.md#a-quantitative-finite-test-for-a-mahler-gap)

A concrete obstruction occurs if the prefix cap is relaxed to $`0.325`$. Let $`\lambda=1.1762808\ldots`$ be Lehmer's degree-ten Salem number and take $`\omega=\lambda`$, $`u=\lambda^2`$. Both generate the same field. A nontrivial collision among the squares of conjugates would force the irreducible polynomial of $`\lambda`$ to share a root with its reflection, and hence to be even, whereas its degree-nine coefficient is one. Here $`H(u)=2\log\lambda<0.325`$. [Lehmer's polynomial and its conjugates](https://www.math.fsu.edu/~hironaka/papers/salem.pdf#page=3)

For each $`v\in\{\lambda,\lambda^2\}`$, $`1<v<2`$ and $`v`$ is the sole expanding conjugate. The binary fractional expansion fills $`[0,1/(v-1)]`$ since the two first-digit subintervals cover it. After scaling by $`v^m`$, intervals of length $`1/(v-1)`$ starting at native width-$`m`$ endpoints cover an interval of length $`v^m/(v-1)`$. Together with the embedding upper bound this gives $`\log|A_m(v)|=m\log v+O(\log m)`$. The same estimates apply at width $`b`$. At the reductions these word sets transfer at $`m`$ by the norm cutoff. Completely split primes supply positive density, and those where the reduction of $`u`$ has order at most $`p^{1/3}`$ have zero density by the norm-product sieve. Thus at a positive fraction of primes in every large dyad the widened cap permits

```math
 0\le 2\log|A_m(x)|-\log|A_m(y)|=O(\log m),\qquad
 Z_2/Z_1\ge m^{-O(1)}.
```

For these fixed sources the same proof of (1) applies directly, using $`s=2\log\lambda`$ for the single window and $`s=\log\lambda`$ for the root windows. The unresolved range concerns lower prefix growth.

## Which subcollections of lanes have independent low-energy constraints

Fix any integer $`D\ge2`$. Write $`x^D=y`$ at a prime satisfying the original prefix and order tests, and choose the associated native root $`\omega^D=u`$. As before, $`e=[K(\omega):K]`$ for $`K=\mathbb Q(u)`$, and $`H(\omega)=eH/D`$. For every subset $`I`$ of $`\{0,\ldots,D-1\}`$ define

```math
 r(I)=\dim_K\mathop{\mathrm{span}}_K\{\omega^a:a\in I\},\qquad
 Z(I)=\#\{h:E_y(x^a h)\le1/m\text{ for every }a\in I\}.
```

Outside $`O_D(X/(\log X)^4)`$ primes in each dyad $`[X,2X)`$, simultaneously at every eligible mark, every root and every choice of $`I`$,

```math
                  \log Z(I)=(\log p-r(I)mH)_+ +O_D(d\log m).              \tag{5}
```

For every fixed $`\eta>0`$, the same estimate holds at **every** sufficiently large eligible prime whenever $`eH\le2\log2-\eta`$. Thus the set of low frequencies detects the relative linear rank of an arbitrary choice of lanes up to saturation at the trivial character. For example all ranks are separated before saturation when $`D\le6`$, because $`6(0.204)<2\log2`$ and $`d\log m=o(mH)`$. Formula (5) also includes the empty set, with $`Z(\varnothing)=p`$.

To bound the native support for a dependent choice of lanes, take a basis $`\omega^{a_1},\ldots,\omega^{a_r}`$ from them. Express each $`\omega^a`$ uniquely as a linear combination with coefficients $`c_i(a)\in K`$. Fix a primitive $`D`$th root $`\zeta`$. Each relative conjugate of $`\omega`$ is $`\omega\zeta^v`$ for some $`v`$. The columns of the matrix consisting of the conjugates of the basis powers are independent: complete the powers to a $`K`$-basis of the separable field $`K(\omega)`$ and use the invertibility of the full embeddings matrix. Choose $`r`$ rows giving a nonsingular minor. Dividing its columns by $`\omega^{a_i}`$ writes its entries as $`\zeta^{v a_i}`$. Cramer's rule then gives

```math
                      c_i(a)=\omega^{a-a_i}\gamma_i(a),
```

where every $`\gamma_i(a)`$ belongs to a finite list of ratios of cyclotomic minors depending only on $`D`$. All conjugates of that list have bounded absolute value depending only on $`D`$, and a fixed positive integer $`T_D`$ clears all denominators. Since $`\omega`$ is a unit, $`T_D c_i(a)`$ is an algebraic integer in $`K`$. At every embedding $`\sigma`$ of $`K`$, extending it to the compositum shows

```math
         |\sigma c_i(a)|\le C_D\max(|\sigma u|,|\sigma u|^{-1}).
```

For any digit cap $`k`$, the $`i`$th coordinate of an endpoint on the chosen lanes lies in $`T_D^{-1}\mathcal O_K`$. Its conjugate absolute values are bounded by $`C_Dkm\max(1,|\sigma u|)^{m-1}\max(|\sigma u|,|\sigma u|^{-1})`$. The last factors have product $`e^{2H}`$ over all embeddings since $`u`$ is a unit. Applying the cell count from (2) after clearing $`T_D`$, separately to the $`r`$ coordinates, gives native support at most $`\exp[r mH+O_D(d\log(2km))]`$. This estimate uses the actual rank even if the selected exponents have gaps.

Let $`F_I`$ be the product of the fair Fourier intensities over the chosen lanes. Taking $`k=(D+4)m^2`$, Cauchy–Schwarz gives a lower bound for the mean of $`F_I^k`$ from this support estimate, both natively and at the prime. Outside the tested band $`F_I^k\le e^{-k/m}`$. The trivial frequency and this moment consequently give the lower bound of (5). For the upper bound use $`k_0`$ from (3). At every passing frequency $`F_I\ge e^{-2D/m}`$. The **native** mean of $`F_I^{k_0}`$ is at most $`\exp[-r mH+O_D(1)]`$. Indeed discarding all the dependent lanes increases the nonnegative integrand on the native character torus. For the remaining lanes an endpoint equality separates into $`r`$ independent equalities at $`u`$, so the collision probabilities multiply and (3) applies in each lane.

When $`eH\le2\log2-\eta`$, every signed return tested by the $`k_0`$th moment transfers deterministically. Its nonzero native value has log absolute norm at most $`ed\log(Dk_0m)+(Dm-1)eH/D<\log p`$. This proves the all-prime assertion. For general $`e`$ and fixed $`D`$, each such nonzero difference still has only $`O_D(1)`$ dyadic prime divisors by the same norm bound. Put the true collision-pair weights on these nonzero differences: the sum over dyadic primes of the weight whose norm they divide is $`O_D(1)`$. At any reduction of the given root this weight bounds the excess of the modular moment over the native moment.

There are at most $`\exp(Cd)`$ native minimal polynomials $`P`$ of degree $`d`$ and measure below two, and at most $`D`$ irreducible factors of $`P(X^D)`$ for each $`P`$, since each root factor has degree at least $`d`$. For one choice of $`P`$, root factor and lane subset, exclude primes at which its excess-weight bound exceeds $`e^{(C+1)d}m^5/X`$. Markov's inequality, followed by summation over candidates, lane subsets and degrees, costs $`O_D(X/m^5)`$ primes. The two possible values of $`m`$ in a dyad change this by a constant factor. The upper bound for $`Z(I)/p`$ is now the sum of the native exponential bound and $`e^{O_D(d)}m^5/X`$, multiplied by $`e^{2Dk_0/m}`$. This gives (5) on the claimed set. [Dubickas and Konyagin, count of bounded-measure polynomials, formula (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

At prime spacing $`D`$ the rank simplifies to $`r(I)=\min(e,|I|)`$ for **every** subset. After the column factors are removed, the relative embeddings matrix on the selected lanes is the submatrix of the prime-order Fourier matrix on its $`e`$ conjugate rows and its $`|I|`$ chosen columns. Every square minor of that Fourier matrix is nonzero by Chebotarev's theorem on Fourier minors. Thus at spacings three and five equation (5) depends only on the number of tested lanes, uniformly at every eligible prime. [Tao, *An uncertainty principle for cyclic groups of prime order*, Lemma 1.3](https://arxiv.org/pdf/math/0308286#page=3)
